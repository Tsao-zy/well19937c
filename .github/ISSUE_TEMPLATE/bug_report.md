---
name: Bug report
about: Report a value mismatch, crash or build failure
title: ""
labels: bug
assignees: ""
---

## What happened

<!-- A clear description of the problem. -->

## Reproduction

```python
from well19937c import Well19937c

g = Well19937c(<seed>)
value = g.next_gaussian()
print(struct.pack("<d", value).hex())   # bit pattern, please
```

## Expected value

<!-- If this is a bit-exactness issue, give the value Java produces:

    new Well19937c(<seed>).nextGaussian()

and its bit pattern via Double.doubleToRawLongBits(...). -->

## Environment

- OS:
- Python version (`python -VV`):
- C compiler and version (`gcc --version` / `cl --version`):
- numpy version, if the batch helpers are involved:
- well19937c version (`python -c "import well19937c; print(well19937c.__version__)"`):

## Additional context

<!-- Anything else that helps, e.g. the commons-math3 version the Java side uses. -->
