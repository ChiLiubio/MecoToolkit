# Contributing

Contributions are welcome, especially tutorials, example datasets and
corrections to the documentation.

## Before you start

Open an issue before starting a substantial tutorial or skill change, so we can
agree on scope and avoid duplication.

## Tutorials and examples

- Keep examples small enough to live in the repository.
- Include the expected output so a reader can tell whether their run succeeded.
- Screenshots should show the English interface unless the tutorial is
  specifically about the Chinese interface.
- Put data, scripts and expected outputs in the same tutorial folder.

## Skill changes

See [`skill/mecotoolkit/README.md`](skill/mecotoolkit/README.md) for the skill's
usage guide and contract.

- Describe the tool, its parameters, its outputs and its failure modes.
- Keep `references/` in sync with the implementation; the reference files are
  the contract the agent relies on.
- Do not hard-code developer-machine paths or API keys.
- Run the self-test before opening a pull request:

  ```bash
  python skill/mecotoolkit/scripts/selftest.py
  ```

- If a change alters the JSON request or response schema, say so explicitly in
  the pull request and update the relevant reference file.

## Documentation changes

- Keep version-specific statements accurate. If you are unsure, mark the claim
  as unverified instead of presenting it as fact.
- Do not document a path or command that does not exist in the repository.
- Link to the relevant reference file rather than duplicating parameter tables.

## License

By contributing, you agree that your contribution is licensed under the
repository's CC BY 4.0 license (see `LICENSE`). Figures and text contributed by
others remain under their original terms; note the source and license in the
pull request.
