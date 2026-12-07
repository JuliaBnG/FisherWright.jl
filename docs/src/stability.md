# Public API and stability

From version 1.0.0, FisherWright follows
[semantic versioning](https://semver.org) for the items below. A change
that breaks any of them is a new major version (2.0).

## Public API

The public API is the set of exported names:

```@example
using FisherWright
filter(n -> n != :FisherWright, names(FisherWright))
```

For each of these, the following are covered:

- the name;
- its positional arguments and keywords, with their defaults;
- the type of what it returns;
- for types, their documented fields.

Everything else is internal and may change in any release. That
includes the simulation state (`SimState` and its `mate`, `fit` and
`rec` groups), the fields of the mating and fitness objects, and every
name that starts with an underscore. Tables returned as a `DataFrame`
(the pedigree, and the maps of `muts2bitarray` and
`extract_chip_bitarray`) keep their documented columns; new columns may
be added in a minor release.

## Seeded output

A call with the same arguments, seed and number of threads gives the
same result in every 1.x release. The same holds across thread counts
wherever the manual says so.

A release that changes seeded output is a major release, except when the
change fixes a bug. A bug fix that changes seeded output comes in a
minor release, and its release notes say so.

## Result files

Files written by `write_result` carry a format version. Format version 2,
the version of 0.11 and 1.0, is frozen. A 1.x release may add a later
format version, but it reads every earlier one. The tests keep a fixture
file of each format version.

## Julia versions

1.x supports Julia 1.10 (the long-term-support release) and later. Raising
the minimum Julia version is a minor release.
