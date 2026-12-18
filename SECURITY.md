# Security policy

## Supported versions

Only the latest released version receives security fixes while the project is in alpha.

## Reporting a vulnerability

Please **do not open a public issue** for security problems. Use GitHub's
[private vulnerability reporting](https://docs.github.com/en/code-security/security-advisories/guidance-on-reporting-and-writing-information-about-vulnerabilities/privately-reporting-a-security-vulnerability)
("Security" tab → "Report a vulnerability"). You should receive an answer within 7 days.

A wrong calculation result that could affect a custody-transfer quantity is treated with the same priority as a security issue; report it privately if it could be exploited, publicly otherwise.

## Design measures

- **No code execution from data.** Configuration files are parsed with `json.load` only; there is no `eval`, `pickle` or YAML loader. Unknown fields are rejected and file size is capped.
- **No network access.** The library never opens network connections, downloads data or phones home.
- **Safe reports.** HTML reports escape every user-supplied string, embed charts as data URIs, load no external resources and declare a restrictive Content-Security-Policy.
- **Small dependency surface.** Runtime dependencies are NumPy and SciPy only; Matplotlib is optional.
- **Supply chain.** CI runs on pinned GitHub-hosted runners; releases should be published to PyPI with Trusted Publishing (OIDC), never with long-lived API tokens. Dependabot alerts should be enabled on the repository.
- **Input validation.** Physical inputs are range-checked against the validity limits of each procedure; out-of-range values raise instead of extrapolating silently.
