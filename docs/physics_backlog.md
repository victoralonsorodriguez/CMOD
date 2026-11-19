# Physics backlog (for the physics session; not implemented during the migration)

Confirmed bugs and open questions are tracked in the maintainer's project status notes.

Found during the migration:

- The 2025 IMFIT runs use `--gain 4.76 --readnoise 5.0625 --sky 100`, hard-coded. Check where
  these values come from and whether they make sense for noiseless synthetic cubes.
