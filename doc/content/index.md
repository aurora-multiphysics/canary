!config navigation breadcrumbs=False scrollspy=False

# Canary

s with the base [MOOSE](https://mooseframework.inl.gov)
Canary is a collection of tested UKAEA MOOSE demonstration problems, examples, and their
documentation. Every problem here runs with the base [MOOSE](https://mooseframework.inl.gov)
framework alone: Canary ships no application executable of its own, and both the tests and this
documentation are generated using the `moose_test` application found in `MOOSE_DIR`.

## Contents

- [Prequisites](getting_started/prerequisite.md)
- [Example 1: Simple Diffusion](getting_started/example-1.md)
- [Example 2: Transient Heat Transfer](getting_started/example-2.md)
- [Example 3: Linear Elastic Problem](getting_started/example-3.md)
- [Example 4: Static Solenoid Problem](getting_started/example-4.md)

## Building this documentation id=building

```bash
export MOOSE_DIR=/path/to/moose
cd doc
./moosedocs.py build --serve
```
