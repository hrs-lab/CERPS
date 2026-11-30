# Branching policy

## One branch, permanently

`main` is the **only** branch in this repository. There are no long-lived
development branches, no release branches, no `dev`/`next`/`experiment`
branches, and no tags that shadow a branch.

This is not a convention; it is a repository invariant:

- all work lands as commits directly on `main`;
- every push to `main` must pass the test workflow (79 pytest cases + the
  standalone harnesses);
- force-pushes and branch deletions on `main` are blocked by the repository
  ruleset;
- **creating any other branch is not allowed**. The repository ruleset's
  "Restrict creations" rule is the primary enforcement layer; the
  `docs/ci/enforce-single-branch.yml` template is the CI fallback once a
  maintainer with `workflow` scope installs it.

## Why no branch at all

The repository previously carried a `codex/...` development branch. It had
**zero unique paths** relative to `main`; its tree was a strict subset of
`main`, so the merge was a no-op. Keeping a second branch only created a
place for stale copies of `docs/` and `cerps/` to diverge. This repository
is small enough (pure Python + docs, < 100 source files) that trunk-based
development is cheaper than branch management.

## How to contribute without creating a branch

- **Maintainers**: commit directly to `main`. Use small, reviewable commits
  with a `type: summary` subject (`fix:`, `docs:`, `test:`, `audit:`).
- **External contributors**: open a pull request from a **fork**. A fork is a
  different repository; the branch lives in the fork, not here. The PR's
  head ref does not create a branch in `hrs-lab/CERPS`.
- **Patches by email/issue**: send a `git format-patch` or a diff in an
  issue; a maintainer applies it to `main`.

## Enforcement layers

1. **Repository ruleset (primary, UI-only)**: Settings → Rules → Rulesets →
   New branch ruleset:
   - target: `main` (and, for creation restriction, "Include all branches");
   - **Restrict creations**: only the bypass list may create branches;
   - **Require a pull request before merging** on `main` (for external
     contributors);
   - **Block force pushes** and **Restrict deletions** on `main`.
   The fine-grained PAT used by automation has `admin/push` but not
   `administration`, so the ruleset cannot be created through the API; it
   must be set once in the web UI.
2. **CI guard (defense in depth, not yet installed)**: the template
   `docs/ci/enforce-single-branch.yml` runs on `create` for a branch and on
   any push to a non-`main` branch. It attempts
   `DELETE /repos/{owner}/{repo}/git/refs/heads/{branch}` with
   `GITHUB_TOKEN`; if the token lacks permission it fails the run with an
   explicit error. The fine-grained PAT used for this audit has `admin/push`
   but **not** `workflow`, so GitHub rejected a push containing
   `.github/workflows/`; install the template once through the web UI (or a
   token with `workflow` scope).
3. **Documentation**: this file and the README "Branch consolidation" note.

## If a branch is created by mistake

1. Do not merge it.
2. If the CI guard is installed, it will delete it; otherwise delete it manually:
   `git push origin --delete <branch>`.
3. If the branch contains a commit that is not on `main`, cherry-pick that
   commit onto `main` first, then delete the branch. Never merge the branch
   itself: a merge commit would falsely claim a multi-branch history.

## Commit identity

Automation commits use:

```
hrs-lab <77771845+hrs-lab@users.noreply.github.com>
```

Existing commits keep their original authors. History is not rewritten to
change authorship; only new commits use the identity above.
