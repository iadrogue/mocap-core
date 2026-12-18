# Contributing

Thank you for helping. Bug reports, questions, new validations and code are all welcome.

## Reporting a problem

Open an issue with the smallest recording or script that shows it, what you expected and what you got.
If the recording cannot be shared, the C3D header values (`POINT`, `ANALOG`, `FORCE_PLATFORM` groups)
and a few lines of the numbers usually suffice.

## Setting up

```
git clone https://github.com/iadrogue/mocap-core
cd mocap-core
python -m venv .venv && . .venv/bin/activate
pip install -e .[test]
pytest
```

The tests that compare against the public walking dataset are skipped unless the dataset is present; see
[validation/README.md](validation/README.md) for how to download it and set `MOCAPCORE_WALKING_DATA`.

## Changing the numbers

This library aims to reproduce reference values exactly, so a change that alters any output needs:

1. a source: a publication, a standard, or a public dataset that shows the rule (add it to
   [docs/PROVENANCE.md](docs/PROVENANCE.md));
2. the validation run before and after (`python validation/validate_walking.py` and
   `validate_walking_model.py`), with the agreement figures in the pull request;
3. the formula written down in [docs/METHODS.md](docs/METHODS.md).

Rules worked out from proprietary software or its documentation that is not public cannot be accepted.

## Style

Plain NumPy, no new required dependencies without discussion. Keep units in docstrings (metres, newtons,
radians) and say which axes a vector is expressed in.
