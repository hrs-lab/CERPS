# Repository-side enforcement of the single-branch policy

The repository has exactly one branch, `main`, and is meant to keep it that
way. Two ready-to-apply assets live here. **Neither could be applied by the
automation token on 2026-11-06**: `POST /repos/hrs-lab/CERPS/rulesets` and
`PUT .../contents/.github/workflows/*` both returned
`403 Resource not accessible by personal access token` (the fine-grained token
lacks `Administration: write` and `Workflows: read and write`). A one-time
action by the repository owner is therefore required.

## Option A (preferred): import the ruleset

Settings -> Rules -> Rulesets -> *New ruleset* -> *Import as JSON*, paste
`main-only-branch-policy.json`, keep enforcement **Active**, then save.

| rule | effect |
|---|---|
| `creation` | no new branch of any name can be created |
| `deletion` | `main` cannot be deleted |
| `non_fast_forward` | `main` history cannot be force-rewritten |
| bypass actor (admin) | the owner can still lift the policy when needed |

## Option B (fallback): install the deletion workflow

Copy `enforce-single-branch.yml` to
`.github/workflows/enforce-single-branch.yml` (web UI, or push once with a
token holding *Workflows: read and write*). On every `create` event it deletes
any branch whose name is not the default branch. The workflow file is read
from the default branch, so it must reside on `main`.

## CI

`tests.yml` is the test workflow template (pytest suite + five standalone
harnesses). Copy it to `.github/workflows/tests.yml` to enable CI; it is kept
here rather than installed for the same token-permission reason.

Until one of these is applied, "main only" is a convention. The remote
currently has exactly one ref, `main`, and no tags.
