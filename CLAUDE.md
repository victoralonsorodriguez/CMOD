@AGENTS.md

## Claude-specific

- Talk to the maintainer in Spanish, directly and critically; everything written to the repo is
  in English.
- Before touching physics (rule 1), explain the change and wait for confirmation.
- Never commit before the maintainer has reviewed the diff and said OK. Then: small, meaningful
  commits on the working branch (never directly on `main`), ending with Claude's co-author line.
- When closing a phase, report: what was done, what was verified and how, what was not
  verified, and which decisions need approval.
- Out-of-scope physics (resampling, dimming, instrument PSF, noise, fixed-n strategy) goes into
  `docs/physics_backlog.md`; it is not implemented.
