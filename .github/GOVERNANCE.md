# Governance of crywolf

crywolf is a small project led by one maintainer. This page says who decides,
who does what, and what happens if someone is no longer available.

## Roles

| Role | Who | Responsibilities |
|---|---|---|
| Lead maintainer | Diogo B. Provete ([@diogoprov](https://github.com/diogoprov)) | Direction and scope; final decision on changes; releases; correspondence with CRAN (role `cre` in `DESCRIPTION`); security reports; enforcement of the code of conduct; administration of the repository |
| Collaborator with write access | Larissa S. M. Sugai ([@LSMSugai](https://github.com/LSMSugai)) | Can triage issues, review and merge pull requests, and publish releases on GitHub |
| Authors | The people with role `aut` in `DESCRIPTION` | Contributed substantially to the package; are consulted on changes of scope and authorship |
| Contributors | Anyone who opens an issue or a pull request | Follow the [contributing guide](https://github.com/diogoprov/crywolf/blob/main/.github/CONTRIBUTING.md) and the [code of conduct](https://github.com/diogoprov/crywolf/blob/main/.github/CODE_OF_CONDUCT.md) |

## How decisions are made

* Changes are proposed and discussed in public, in
  [issues](https://github.com/diogoprov/crywolf/issues) and pull requests.
  Security problems are the exception: see the
  [security policy](https://github.com/diogoprov/crywolf/blob/main/.github/SECURITY.md).
* The aim is agreement among those taking part. When there is none, the lead
  maintainer decides and gives the reason in the issue or pull request.
* A change to a model, a prior or a default needs evidence as well as working
  code: a test that recovers known parameters, or simulations in `dev/`.
* The interface follows the promises in `help("crywolf-api")`. A change that
  breaks them waits for a major version.
* A contributor with a record of good contributions may be invited to become
  a collaborator by the lead maintainer.

## Continuity

If the lead maintainer cannot continue, for any reason:

* **Issues, pull requests and releases on GitHub** can go on with the
  collaborator who has write access.
* **R-universe** builds the package from this repository, so changes merged
  to `main` still reach users.
* **The source and its history** are public under the GPL (>= 3), and
  releases are archived on
  [Zenodo](https://doi.org/10.5281/zenodo.23385045), so anyone can carry the
  work on in a fork.

The administration of the repository, the CRAN maintainer role, the
R-universe registry, the Zenodo record and the website domain depend on the
lead maintainer alone today.
