# Security Policy

## Supported versions

Security fixes are applied to the current `0.4.x` line. Older versions may not
receive fixes.

## Reporting a vulnerability

Please do **not** open a public issue for a security problem.

Report it privately to <support@mecotoolkit.com> with:

- the affected version (`doctor` output or the app version);
- the operating system and installation type;
- steps to reproduce, or a minimal proof of concept;
- the impact you believe the issue has;
- whether the issue affects the desktop app, the skill scripts, or both.

We will acknowledge the report and coordinate a fix and disclosure timeline.
Please do not include API keys, credentials or private data in the report.

## Scope

This policy covers the contents of this repository (the agent skill, scripts,
tutorials and documentation). Vulnerabilities in the MecoToolkit desktop
application or the microeco engine packages are also handled through the same
address so they can be routed to the right maintainer.

## Safe use of the skill

The skill runs local R code and can read and write files in the directories you
give it. Treat third-party skills and modified scripts as executable code:
review changes before running them, and do not run two writers against the same
dataset state file.
