# Security policy

## Supported versions

Security fixes are made for the latest release of crywolf and for the
development version on the `main` branch. Earlier releases do not receive
fixes; please update to the latest one.

## Reporting a vulnerability

Please do not open a public issue for a security problem. Report it privately
in one of two ways:

* on GitHub, with the
  [private vulnerability report form](https://github.com/diogoprov/crywolf/security/advisories/new);
* by email to the maintainer, at the address in the
  [`DESCRIPTION`](https://github.com/diogoprov/crywolf/blob/main/DESCRIPTION)
  file (the person with the role `cre`), with "crywolf security" in the
  subject.

A useful report has the version of crywolf, the output of `sessionInfo()`,
the steps or the file that reproduce the problem, and what an attacker could
do with it.

You will get a first reply within 14 days. We will then tell you whether we
could confirm the problem and how we plan to fix it. The fix is announced in
`NEWS.md`, with credit to you unless you prefer to stay anonymous. Please
wait for the fix to be released before making the problem public.

## How a report is handled

1. The lead maintainer acknowledges the report and tries to reproduce it.
2. If it is confirmed, the fix is written in private, in a GitHub security
   advisory, with a test that fails without it.
3. The fix goes out in a patch release, and the advisory is published. A
   request for a CVE identifier is made when users need to act.
4. If it is not confirmed, you get the reason.

## What to report here

crywolf runs on your computer with your own permissions. It has no server and
handles no passwords. These are examples of problems to report:

* a data file (a BirdNET table, a validation table or a 'sheepdog' export)
  that makes crywolf run code or write outside the expected folders;
* a way for another user of the computer to replace the compiled model that
  crywolf runs;
* a leaked credential in the repository.

Problems in the packages and programs that crywolf uses, such as 'cmdstanr' or
CmdStan, should go to their own maintainers. Wrong estimates and other
statistical errors are ordinary bugs: please open an
[issue](https://github.com/diogoprov/crywolf/issues).

## Using crywolf safely

* Formulas passed to functions such as `fp_occu()` are R code and are evaluated
  as such. Do not use formulas from a source you do not trust.
* The same applies to saved fits (`.rds` files) and to modified copies of the
  Stan programs, which are compiled and run on your computer.

What crywolf promises in terms of security, and why, is in the
[security requirements](https://github.com/diogoprov/crywolf/blob/main/.github/SECURITY-ASSURANCE.md).
