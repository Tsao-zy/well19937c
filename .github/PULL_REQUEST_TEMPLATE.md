## What does this change

<!-- One or two sentences. Link the issue it closes, if any. -->

## Why

<!-- The problem this solves. -->

## Compatibility

- [ ] This change does not alter any generated value
- [ ] This change **does** alter generated values (breaking; explain below)

<!-- If values change, show a before/after bit pattern and say which
     commons-math3 version the new behaviour matches. -->

## Checklist

- [ ] Tests added or updated
- [ ] `python -m unittest discover -s tests` passes
- [ ] `CHANGELOG.md` updated
- [ ] Benchmarks included if the inner loops changed
- [ ] `__version__` and `setup.cfg` version still in sync (if bumped)
