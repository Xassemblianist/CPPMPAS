# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/ci/cla_check.js (the decision logic of .github/workflows/cla.yml) through node: the decision matrix (the
maintainer by numeric id, the exempt bots, signed and unsigned contributors, commit authors, Co-authored-by trailers,
committers, commits without a GitHub account, incomplete lists, signatures bound to the numeric id and the agreement
version), the signing and recheck comments, the signatures taken from the comments and the record; mutants of the
module, one per rule, each fail a case. CLA.md, CONTRIBUTING.md and the module agree on the version, the phrase and
the signature file. The workflow itself: no checkout, no run: step, actions pinned by full commit SHA, permissions none
at the top, comment bodies only inside contains(). Exit 77 (skip) without node."""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MODULE = os.path.join(ROOT, "tools", "ci", "cla_check.js")
WORKFLOW = os.path.join(ROOT, ".github", "workflows", "cla.yml")
CLA_MD = os.path.join(ROOT, "CLA.md")
CONTRIBUTING = os.path.join(ROOT, "CONTRIBUTING.md")
NODE = shutil.which("node") or shutil.which("nodejs")

# helpers of the cases: G a GraphQL GitActor, K a commit (normalizeCommit of the workflow's query), S an account,
# REC a record with these [login, id] signatures of this version, D the state for (pull request author, commits,
# record, incomplete), R the full requiredSigners + decide result, A a comment
PRELUDE = r"""
const P = m.PHRASE, H = 'a'.repeat(64), OWN = m.OWNER_ID;
const SHA1 = '0123456789abcdef0123456789abcdef01234567', SHA2 = 'fedcba9876543210fedcba9876543210fedcba98';
const G = (login, id, email) => ({email: email || (login || 'x') + '@example.org', user: login ? {login, databaseId: id} : null});
const K = (oid, authors, message, committer, total) => m.normalizeCommit({oid, message: message || '',
  authors: {totalCount: total === undefined ? authors.length : total, nodes: authors}, committer: committer || null});
const S = (login, id) => ({login, id});
const REC = (...sigs) => ({version: m.CLA_VERSION, signedContributors: sigs.map(([login, id, v]) =>
  ({login, id, version: v || m.CLA_VERSION, agreementSha256: H}))});
const R = (pra, commits, rec, inc) => { const q = m.requiredSigners(pra, commits); return m.decide(q.signers, q.unresolved, rec, inc); };
const D = (pra, commits, rec, inc) => R(pra, commits, rec, inc).state;
const A = (id, login, uid, body, at, type) => ({id, user: {login, id: uid, type: type || 'User'}, body,
  created_at: at || '2026-12-12T00:00:0' + id + 'Z', updated_at: at || '2026-12-12T00:00:0' + id + 'Z', html_url: 'u' + id});
const META = {agreementSha256: H, repository: 'o/r', pullRequestNo: 5};
const ALICE = S('alice', 11), BOB = S('bob', 12), CAROL = S('carol', 13);
const CA = (name, email) => '\n\nCo-authored-by: ' + name + ' <' + email + '>';
"""

# each case: the call (JavaScript expression) and its expected JSON value
CASES = [
    # the decision matrix
    ("D(S('Xassemblianist', OWN), [K(SHA1, [G('Xassemblianist', OWN)])], m.emptyRecord())", "success"),
    ("D(S('renamed-owner', OWN), [K(SHA1, [G('renamed-owner', OWN)])], m.emptyRecord())", "success"),
    ("D(S('Xassemblianist', 999), [K(SHA1, [G('Xassemblianist', 999)])], m.emptyRecord())", "failure"),
    ("D(S('dependabot[bot]', 49699333), [K(SHA1, [{email: '49699333+dependabot[bot]@users.noreply.github.com', "
     "user: null}])], m.emptyRecord())", "success"),
    ("D(S('renovate[bot]', 29139614), [K(SHA1, [{email: '29139614+renovate[bot]@users.noreply.github.com', "
     "user: null}])], m.emptyRecord())", "failure"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], m.emptyRecord())", "failure"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], REC(['alice', 11]))", "success"),
    ("R(ALICE, [K(SHA1, [G('alice', 11)]), K(SHA2, [G('bob', 12)])], REC(['alice', 11])).missing", ["bob"]),
    ("R(ALICE, [K(SHA1, [G('alice', 11), G('carol', 13, 'c@x.org')], 'fix' + CA('Carol', 'C@x.org'))], "
     "REC(['alice', 11])).missing", ["carol"]),
    ("D(ALICE, [K(SHA1, [G('alice', 11), G('carol', 13, 'c@x.org')], 'fix' + CA('Carol', 'c@x.org'))], "
     "REC(['alice', 11], ['carol', 13]))", "success"),
    ("R(ALICE, [K(SHA1, [G('alice', 11), {email: 'c@x.org', user: null}], 'fix' + CA('Carol', 'c@x.org'))], "
     "REC(['alice', 11])).unresolved", ["0123456789ab"]),
    ("R(ALICE, [K(SHA1, [G('alice', 11)], 'fix' + CA('Carol', 'c@x.org'))], REC(['alice', 11])).unresolved",
     ["0123456789ab"]),
    ("D(ALICE, [K(SHA1, [G('alice', 11)], 'fix\\n\\nCo-authored-by: Carol')], REC(['alice', 11]))", "failure"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)], '', null, 2)], REC(['alice', 11]))", "failure"),
    ("R(ALICE, [K(SHA1, [{email: 'eve@example.org', user: null}])], REC(['alice', 11])).unresolved", ["0123456789ab"]),
    ("m.commentBody(R(ALICE, [{sha: SHA1, message: '', authorsComplete: true, authors: [{email: 'e@x', account: null}],"
     " committer: null, name: 'Eve Example'}], REC(['alice', 11])), 'U').includes('Eve')", False),
    ("D(ALICE, [K(SHA1, [G('alice', 11)], '', G('web-flow', 19864447))], REC(['alice', 11]))", "success"),
    ("R(ALICE, [K(SHA1, [G('alice', 11)], '', G('dave', 14))], REC(['alice', 11])).missing", ["dave"]),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], REC(['alice', 11]), true)", "failure"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], REC(['alice', 999]))", "failure"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], REC(['old-alice-name', 11]))", "success"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], REC(['alice', 11, '0.9']))", "failure"),
    ("D(ALICE, [K(SHA1, [G('alice', 11)])], {signedContributors: [{login: 'alice', id: 11, version: m.CLA_VERSION}]})",
     "failure"),
    ("D(S('alice', null), [], REC(['alice', 11]))", "failure"),
    ("m.actorAccount({email: '1+mallory@users.noreply.github.com', user: null})", None),
    ("m.decide([{login: 'x'.repeat(200), id: 1}], [], m.emptyRecord()).description.length <= 140", True),
    # the signing and recheck comments
    ("m.isSignComment(P)", True),
    ("m.isSignComment('  ' + P + ' \\r\\n')", True),
    ("m.isSignComment(P + '.')", False),
    ("m.isSignComment('Hello,\\n' + P)", False),
    ("m.isSignComment('> ' + P)", False),
    ("m.isSignComment(P.toLowerCase())", False),
    ("m.isSignComment('I have read the CLA Document and I hereby sign the CLA')", False),
    ("m.isSignComment(m.commentBody(m.decide([ALICE], [], m.emptyRecord()), 'U'))", False),
    ("m.isSignComment(null)", False),
    ("m.isRecheckComment(' /cla recheck\\n')", True),
    ("m.isRecheckComment('please /cla recheck')", False),
    ("P.includes('version ' + m.CLA_VERSION)", True),
    ("m.agreementVersion('# Agreement, version 2.1\\ntext')", "2.1"),
    ("m.agreementVersion('# Agreement\\nversion 1.0')", None),
    # signatures from the comments
    ("m.signaturesFromComments([A(1, 'alice', 11, P)], [ALICE], m.emptyRecord(), META).map((s) => [s.id, s.commentId])",
     [[11, 1]]),
    ("m.signaturesFromComments([A(1, 'mallory', 66, P)], [ALICE], m.emptyRecord(), META).length", 0),
    ("m.signaturesFromComments([A(1, 'alice', 66, P)], [ALICE], m.emptyRecord(), META).length", 0),
    ("m.signaturesFromComments([A(1, 'alice', 11, P, null, 'Bot')], [ALICE], m.emptyRecord(), META).length", 0),
    ("m.signaturesFromComments([A(1, 'alice', 11, 'lgtm ' + P)], [ALICE], m.emptyRecord(), META).length", 0),
    ("m.signaturesFromComments([A(1, 'alice', 11, P)], [ALICE], REC(['alice', 11]), META).length", 0),
    ("m.signaturesFromComments([A(2, 'alice', 11, P), A(1, 'alice', 11, P)], [ALICE], m.emptyRecord(), META)"
     ".map((s) => s.commentId)", [1]),
    ("m.signaturesFromComments([A(1, 'Xassemblianist', OWN, P)], [S('Xassemblianist', OWN)], m.emptyRecord(), META)"
     ".length", 0),
    # the record
    ("m.addSignature(m.emptyRecord(), {login: 'alice', id: 11, agreementSha256: H, repository: 'o/r', "
     "pullRequestNo: 5, commentId: 7, commentUrl: 'u', commentCreatedAt: 't0', commentUpdatedAt: 't1'})",
     {"version": "1.0", "signedContributors": [
         {"login": "alice", "id": 11, "version": "1.0", "agreementSha256": "a" * 64, "repository": "o/r",
          "pullRequestNo": 5, "commentId": 7, "commentUrl": "u", "commentCreatedAt": "t0", "commentUpdatedAt": "t1"}]}),
    ("m.addSignature(m.emptyRecord(), {login: 'alice', id: 11})", "ERROR"),
    ("m.addSignature(m.emptyRecord(), {login: 'alice', agreementSha256: H})", "ERROR"),
    ("(() => { const r = m.addSignature(m.emptyRecord(), {login: 'a', id: 1, agreementSha256: H}); "
     "return m.addSignature(r, {login: 'A', id: 1, agreementSha256: H}) === r && r.signedContributors.length === 1; })()",
     True),
    ("m.validRecord({signedContributors: []})", False),
    # the comment
    ("m.commentBody(m.decide([ALICE], [], m.emptyRecord()), 'U').includes('```text\\n' + P + '\\n```')", True),
    ("m.commentBody(m.decide([ALICE], [], m.emptyRecord()), 'U').startsWith(m.MARKER)", True),
    ("m.commentBody(m.decide([], [], m.emptyRecord()), 'U').includes(P)", False),
]

# (name, replacement applied to the module source) -> some case must fail
MUTANTS = [
    ("signature by login", ("s && s.id === user.id && s.version", "s && (s.id === user.id || s.login === user.login) && s.version")),
    ("version ignored", (" && s.version === CLA_VERSION);", ");")),
    ("record version ignored", ("r.version === CLA_VERSION && Array", "Array")),
    ("co-author trailers ignored", ("for (const t of coAuthorTrailers(c.message)) {", "for (const t of []) {")),
    ("co-author accounts ignored", ("if (a.account) add(a.account);", "if (a.account && a === c.authors[0]) add(a.account);")),
    ("incomplete authors accepted", ("if (!c.authorsComplete) flag(c);", "")),
    ("incomplete list accepted", ("if (incomplete)\n", "if (false)\n")),
    ("unlinked authors ignored", ("else flag(c);", "else void 0;")),
    ("committers ignored", ('if (c.committer && c.committer.login !== "web-flow") add(c.committer);', "")),
    ("web-flow required", (' && c.committer.login !== "web-flow"', "")),
    ("pull request author without id accepted", ('else unresolved.push("pull request author");', "")),
    ("record not consulted", ("!isExempt(u) && !hasSigned(record, u)", "!isExempt(u)")),
    ("phrase as substring", ('return typeof body === "string" && body.trim() === PHRASE;',
                             'return typeof body === "string" && body.includes(PHRASE);')),
    ("final period accepted", ('return typeof body === "string" && body.trim() === PHRASE;',
                               'return typeof body === "string" && body.trim().replace(/\\.$/, "") === PHRASE;')),
    ("case-insensitive phrase", ('return typeof body === "string" && body.trim() === PHRASE;',
                                 'return typeof body === "string" && body.trim().toLowerCase() === PHRASE.toLowerCase();')),
    ("recheck as substring", ("body.trim() === RECHECK", "body.includes(RECHECK)")),
    ("owner by login", ("if (user.id === OWNER_ID) return true;",
                        "if (user.id === OWNER_ID || user.login === \"Xassemblianist\") return true;")),
    ("any bot exempt", ("EXEMPT_BOTS.includes(user.login.toLowerCase())", "user.login.toLowerCase().endsWith(\"[bot]\")")),
    ("no-reply of any account", ("([A-Za-z0-9-]+\\[bot\\])@users", "([A-Za-z0-9-]+(?:\\[bot\\])?)@users")),
    ("comment signer by login", ("signers.find((s) => s.id === u.id)", "signers.find((s) => s.login === u.login)")),
    ("bot comments sign", ('u.type !== "User" || ', "")),
    ("exempt accounts recorded", (" || isExempt(signer) ||", " ||")),
    ("latest comment kept", ("String(a.created_at).localeCompare(String(b.created_at))",
                             "String(b.created_at).localeCompare(String(a.created_at))")),
    ("agreement hash optional", ('if (!/^[0-9a-f]{64}$/.test(sig.agreementSha256 || "")) throw', "if (false) throw")),
    ("id optional", ("if (!sig || !isId(sig.id) || typeof", "if (!sig || typeof")),
]


def run_cases(module_path):
    """[value] from node for every case of CASES on the module at module_path"""
    script = ("const m = require(%s);\n" % json.dumps(module_path) + PRELUDE + "const out = [];\n" +
              "".join("out.push((() => { try { const v = %s; return v === undefined ? null : v; } "
                      "catch (e) { return 'ERROR'; } })());\n" % e for e, _ in CASES) +
              "console.log(JSON.stringify(out));\n")
    r = subprocess.run([NODE, "-e", script], capture_output=True, text=True, timeout=60)
    if r.returncode:
        raise RuntimeError(r.stderr)
    return json.loads(r.stdout)


def node_eval(expr):
    r = subprocess.run([NODE, "-e", "const m = require(%s); console.log(JSON.stringify(%s));" %
                        (json.dumps(MODULE), expr)], capture_output=True, text=True, timeout=60)
    if r.returncode:
        raise RuntimeError(r.stderr)
    return json.loads(r.stdout)


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


@unittest.skipIf(NODE is None, "node is not installed")
class Logic(unittest.TestCase):
    def test_cases(self):
        got = run_cases(MODULE)
        for (expr, want), value in zip(CASES, got):
            self.assertEqual(value, want, expr)

    def test_mutants_fail(self):
        src = read(MODULE)
        with tempfile.TemporaryDirectory() as d:
            for name, (old, new) in MUTANTS:
                self.assertEqual(src.count(old), 1, name)
                path = os.path.join(d, name.replace(" ", "_") + ".js")
                with open(path, "w", encoding="utf-8") as f:
                    f.write(src.replace(old, new, 1))
                got = run_cases(path)
                failed = [e for (e, want), v in zip(CASES, got) if v != want]
                self.assertTrue(failed, f"mutant '{name}' passes every case")


@unittest.skipIf(NODE is None, "node is not installed")
class Documents(unittest.TestCase):
    """CLA.md, CONTRIBUTING.md and the module: one version, one phrase, one signature file"""

    def test_agreement_version_phrase_path(self):
        version, phrase, path = node_eval("[m.CLA_VERSION, m.PHRASE, m.SIGNATURE_PATH]")
        cla, contributing = read(CLA_MD), read(CONTRIBUTING)
        self.assertEqual(node_eval("m.agreementVersion(%s)" % json.dumps(cla)), version)
        for name, text in (("CLA.md", cla), ("CONTRIBUTING.md", contributing)):
            self.assertIn("```text\n%s\n```" % phrase, text, name)
            self.assertIn(path, text, name)
            self.assertNotIn("signatures/cla.json", text, name)
        self.assertEqual(path, "signatures/cla-%s.json" % version)
        self.assertNotIn("Option Two", cla)
        self.assertIn("Option Five", cla)


class Workflow(unittest.TestCase):
    def test_hardening(self):
        text = read(WORKFLOW)
        body = "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("#"))
        self.assertNotIn("actions/checkout", body)
        self.assertIsNone(re.search(r"^\s*(-\s*)?run:", body, re.M), "a run: step")
        self.assertRegex(body, r"(?m)^permissions: \{\}$")
        uses = re.findall(r"(?m)^\s*(?:-\s*)?uses:\s*(\S+)", body)
        self.assertTrue(uses)
        for u in uses:
            self.assertRegex(u, r"^actions/github-script@[0-9a-f]{40}$", u)
        self.assertIn("pull_request_target", body)
        self.assertIn("issue_comment", body)
        self.assertIn("ref: context.sha", body)  # the logic and CLA.md from the workflow's own commit
        self.assertNotIn("head.ref", body)
        # event text in an expression only as the first argument of contains()
        for m in re.finditer(r"github\.event\.comment\.body", body):
            self.assertTrue(body[:m.start()].endswith("contains("), body[m.start() - 30:m.end()])
        self.assertNotIn("github.event.comment.user", body)

    def test_decisions_wired(self):
        body = "\n".join(l for l in read(WORKFLOW).splitlines() if not l.lstrip().startswith("#"))
        self.assertNotRegex(body, r"['`]signatures/")  # the path is the module's (versioned)
        self.assertIn("cla.SIGNATURE_PATH", body)
        self.assertIn("blob/${context.sha}/CLA.md", body)  # the status links the agreement that was checked
        self.assertIn("cla.agreementVersion(", body)
        self.assertIn("createHash('sha256')", body)
        self.assertRegex(body, r"authors\(first: \d+\) \{ totalCount")  # co-authors, with their count
        self.assertNotRegex(body, r"nodes \{[^}]*\bname\b")  # Git names are never fetched
        self.assertIn("commits.length !== pr.commits", body)  # the 250-commit limit
        self.assertIn("cla.signaturesFromComments(", body)
        self.assertIn("e.status !== 409 && e.status !== 422", body)  # concurrent signatures
        self.assertIn("cla.isRecheckComment(", body)
        self.assertIn("c.user.login === cla.COMMENT_BOT_LOGIN", body)
        self.assertIn("cla.validRecord(", body)
        self.assertIn("git.getRef(", body)


if __name__ == "__main__":
    if NODE is None:
        print("skip: node is not installed")
        res = unittest.main(argv=[sys.argv[0], "Workflow"], exit=False).result
        sys.exit(77 if res.wasSuccessful() else 1)
    unittest.main()
