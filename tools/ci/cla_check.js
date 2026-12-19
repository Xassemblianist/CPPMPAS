// SPDX-License-Identifier: GPL-3.0-or-later
// Pure CLA decision logic (no network) of .github/workflows/cla.yml. The workflow loads this file from the trusted
// default-branch commit (github.sha) through the contents API and executes it inside actions/github-script. Pull
// request code is never executed. Tests: tests/tools/test_cla_check.py (ctest cla_check, through node).
"use strict";

// The agreement version. CLA.md's first line names it, the signing phrase contains it and the signatures of each
// version are kept in their own file: a new version that needs new consent raises it, so earlier signatures and
// earlier comments do not count for it.
const CLA_VERSION = "1.0";
const PHRASE = `I have read the CLA Document version ${CLA_VERSION} and I hereby sign the CLA`;
const RECHECK = "/cla recheck";
const SIGNATURE_BRANCH = "cla-signatures";
const SIGNATURE_PATH = `signatures/cla-${CLA_VERSION}.json`;
const MARKER = "<!-- cppmpas-cla-check -->";
const COMMENT_BOT_LOGIN = "github-actions[bot]";  // the account that posts the workflow's comment

// Exempt from signing: the maintainer by numeric GitHub account id (a login can be renamed and reused), and these
// GitHub App bots by login (a login ending in "[bot]" cannot be taken by a user account).
const OWNER_ID = 106768809;
const EXEMPT_BOTS = ["dependabot[bot]", "github-actions[bot]"];

const isId = (v) => Number.isSafeInteger(v) && v > 0;

function isExempt(user) {
  if (!user || !isId(user.id)) return false;
  if (user.id === OWNER_ID) return true;
  return typeof user.login === "string" && EXEMPT_BOTS.includes(user.login.toLowerCase());
}

// A comment signs only when its whole body, apart from surrounding white space, is the phrase (CLA.md section 6).
function isSignComment(body) {
  return typeof body === "string" && body.trim() === PHRASE;
}

function isRecheckComment(body) {
  return typeof body === "string" && body.trim() === RECHECK;
}

// the version named by CLA.md's first line ("# ... version X"), or null
function agreementVersion(text) {
  if (typeof text !== "string") return null;
  const m = /^# [^\n]*\bversion ([0-9]+(?:\.[0-9]+)*)[ \t]*\r?$/m.exec(text.split("\n", 1)[0]);
  return m ? m[1] : null;
}

// Co-authored-by trailers of a commit message: [{email}] (lower case), {email: null} for a trailer without <address>
function coAuthorTrailers(message) {
  const out = [];
  if (typeof message !== "string") return out;
  for (const line of message.split(/\r?\n/)) {
    if (!/^\s*co-authored-by\s*:/i.test(line)) continue;
    const m = /<([^<>\s]+@[^<>\s]+)>\s*$/.exec(line);
    out.push({ email: m ? m[1].toLowerCase() : null });
  }
  return out;
}

// A GitHub actor from a GraphQL GitActor ({email, user: {login, databaseId} | null}): the linked account, or for
// a GitHub App bot (no User object) the account its no-reply address names; null when it has no GitHub account.
function actorAccount(a) {
  if (!a) return null;
  if (a.user && typeof a.user.login === "string" && isId(a.user.databaseId))
    return { login: a.user.login, id: a.user.databaseId };
  const m = /^([0-9]+)\+([A-Za-z0-9-]+\[bot\])@users\.noreply\.github\.com$/i.exec(a.email || "");
  if (m && isId(Number(m[1]))) return { login: m[2], id: Number(m[1]) };
  return null;
}

// one commit of the GraphQL query of the workflow (PullRequestCommit.commit) in the form requiredSigners takes
function normalizeCommit(c) {
  const authors = (c && c.authors && c.authors.nodes) || [];
  return {
    sha: (c && c.oid) || "",
    message: (c && c.message) || "",
    authors: authors.map((a) => ({ email: ((a && a.email) || "").toLowerCase(), account: actorAccount(a) })),
    authorsComplete: !!(c && c.authors) && c.authors.totalCount === authors.length && authors.length > 0,
    committer: actorAccount(c && c.committer),
  };
}

const shortRef = (sha) => (/^[0-9a-f]{40}$/i.test(sha || "") ? sha.slice(0, 12).toLowerCase() : "unknown commit");

// Who must sign: the pull request's author, every author and co-author of every commit and every committer with a
// GitHub account (GitHub's web-flow excluded). `unresolved` lists the commits (short SHA, never the Git names) with
// an author or a Co-authored-by trailer that is not linked to a GitHub account: they block the check.
// prAuthor: {login, id}; commits: normalizeCommit results
function requiredSigners(prAuthor, commits) {
  const byId = new Map();
  const unresolved = [];
  const add = (u) => {
    if (u && isId(u.id) && typeof u.login === "string" && !byId.has(u.id)) byId.set(u.id, { login: u.login, id: u.id });
  };
  const flag = (c) => {
    const r = shortRef(c.sha);
    if (!unresolved.includes(r)) unresolved.push(r);
  };
  if (prAuthor && isId(prAuthor.id)) add(prAuthor);
  else unresolved.push("pull request author");
  for (const c of commits || []) {
    if (!c.authorsComplete) flag(c);
    for (const a of c.authors || []) {
      if (a.account) add(a.account);
      else flag(c);
    }
    for (const t of coAuthorTrailers(c.message)) {
      const linked = t.email && (c.authors || []).some((a) => a.email === t.email && a.account);
      if (!linked) flag(c);
    }
    if (c.committer && c.committer.login !== "web-flow") add(c.committer);
  }
  return { signers: [...byId.values()], unresolved };
}

// the signature record of this version: {version, signedContributors: [{login, id, version, agreementSha256,
// repository, pullRequestNo, commentId, commentUrl, commentCreatedAt, commentUpdatedAt}]}
function emptyRecord() {
  return { version: CLA_VERSION, signedContributors: [] };
}

function validRecord(r) {
  return !!r && typeof r === "object" && r.version === CLA_VERSION && Array.isArray(r.signedContributors);
}

// signed this version: by numeric account id only (never by login)
function hasSigned(record, user) {
  return !!user && isId(user.id) && validRecord(record) &&
    record.signedContributors.some((s) => s && s.id === user.id && s.version === CLA_VERSION);
}

// the record with this signature added (the same object when the account has signed this version already)
function addSignature(record, sig) {
  const r = validRecord(record) ? record : emptyRecord();
  if (!sig || !isId(sig.id) || typeof sig.login !== "string") throw new Error("signature without a numeric account id");
  if (!/^[0-9a-f]{64}$/.test(sig.agreementSha256 || "")) throw new Error("signature without the agreement's SHA-256");
  if (hasSigned(r, sig)) return r;
  return {
    ...r,
    signedContributors: [...r.signedContributors, {
      login: sig.login, id: sig.id, version: CLA_VERSION, agreementSha256: sig.agreementSha256,
      repository: sig.repository, pullRequestNo: sig.pullRequestNo, commentId: sig.commentId,
      commentUrl: sig.commentUrl, commentCreatedAt: sig.commentCreatedAt, commentUpdatedAt: sig.commentUpdatedAt,
    }],
  };
}

// The signatures the pull request's comments carry: the earliest signing comment of each required, not exempt,
// not yet signed account, posted by that account itself. Every run reads all comments, so a run that GitHub drops
// (concurrency) or that fails loses no signature: the next run records it.
// comments: issues.listComments items; meta: {agreementSha256, repository, pullRequestNo}
function signaturesFromComments(comments, signers, record, meta) {
  const out = [];
  const seen = new Set();
  const sorted = [...(comments || [])].sort((a, b) => String(a.created_at).localeCompare(String(b.created_at)));
  for (const c of sorted) {
    const u = c && c.user;
    if (!u || u.type !== "User" || !isId(u.id) || !isSignComment(c.body)) continue;
    const signer = signers.find((s) => s.id === u.id);
    if (!signer || seen.has(u.id) || isExempt(signer) || hasSigned(record, signer)) continue;
    seen.add(u.id);
    out.push({
      login: u.login, id: u.id, agreementSha256: meta.agreementSha256, repository: meta.repository,
      pullRequestNo: meta.pullRequestNo, commentId: c.id, commentUrl: c.html_url,
      commentCreatedAt: c.created_at, commentUpdatedAt: c.updated_at,
    });
  }
  return out;
}

// the commit status: {state: "success" | "failure", description, missing: [logins], unresolved, incomplete}
// incomplete: the commit list of the pull request could not be read in full (GitHub lists at most 250 commits)
function decide(signers, unresolved, record, incomplete = false) {
  const missing = signers.filter((u) => !isExempt(u) && !hasSigned(record, u)).map((u) => u.login);
  const bad = unresolved || [];
  if (incomplete)
    return { state: "failure", description: "CLA cannot verify every commit of this pull request (more than 250 " +
      "commits?): split it or ask a maintainer", missing, unresolved: bad, incomplete: true };
  if (missing.length === 0 && bad.length === 0)
    return { state: "success", description: "All required CLA signatures are present", missing, unresolved: bad,
      incomplete: false };
  const parts = [];
  if (missing.length) parts.push(`not signed: ${missing.join(", ")}`);
  if (bad.length) parts.push(`unverified commit authors in ${bad.length} commit(s)`);
  let description = `CLA ${parts.join("; ")}`;
  if (description.length > 140) description = description.slice(0, 137) + "...";  // the API's limit
  return { state: "failure", description, missing, unresolved: bad, incomplete: false };
}

// the workflow's comment on the pull request (posted when the check fails, updated when the state changes)
function commentBody(decision, claUrl) {
  if (decision.state === "success")
    return `${MARKER}\nAll required [CLA](${claUrl}) signatures are present. Thank you.`;
  const lines = [MARKER, `Thank you for the pull request. Before it can be merged, each contributor needs to accept ` +
    `the [Contributor License Agreement](${claUrl}) (version ${CLA_VERSION}).`];
  if (decision.missing.length) {
    lines.push("", `To sign, ${decision.missing.map((l) => "@" + l).join(", ")}: post a separate comment on this ` +
      "pull request containing only the following text:", "", "```text", PHRASE, "```");
  }
  if (decision.unresolved.length) {
    lines.push("", `Some commit authors or co-authors could not be linked to a GitHub account (commits ` +
      `${decision.unresolved.join(", ")}). Add the commit e-mail addresses to the GitHub accounts and push again, or ` +
      "contact a maintainer before merging.");
  }
  if (decision.incomplete) {
    lines.push("", "The commit list of this pull request could not be read in full, so the check cannot verify " +
      "every author. Split the pull request or contact a maintainer.");
  }
  lines.push("", `Already signed? Comment \`${RECHECK}\` to run the check again.`);
  return lines.join("\n");
}

module.exports = {
  CLA_VERSION, PHRASE, RECHECK, SIGNATURE_BRANCH, SIGNATURE_PATH, MARKER, COMMENT_BOT_LOGIN, OWNER_ID, EXEMPT_BOTS,
  isExempt, isSignComment, isRecheckComment, agreementVersion, coAuthorTrailers, actorAccount, normalizeCommit,
  requiredSigners, emptyRecord, validRecord, hasSigned, addSignature, signaturesFromComments, decide, commentBody,
};
