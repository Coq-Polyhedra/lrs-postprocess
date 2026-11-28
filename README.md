# lrs-postprocess

`lrs-postprocess` builds certificates from `lrslib` output and exports them
in a binary format readable from Coq using
[`coq-binreader`](https://github.com/Coq-Polyhedra/coq-binreader). The
certificates are checked by the verified checker of `homology-checker`.

The tool uses the output of the lrslib enumeration algorithm. Vertex coordinates and rational
numbers are kept as strings in the JSON certificate.

## Build

```bash
make
```

`make test` runs the unit tests and `make clean` removes the build directory.

The binary is then:

```bash
./target/release/lrs-postprocess
```

## Command-line interface

### Generate a JSON certificate

```bash
./target/release/lrs-postprocess postprocess input.ine output.ext --pretty > certificate.json
```

Options:

```text
--pretty       Pretty-print JSON output
--k0 INDEX     Choose the root vertex item index, 0-based
--source INDEX Source vertex of the distance certificate, as a 0-based position
               in the lexicographic order of the vertex coordinates (default 0)
--bin          Output the certificate in binary format for coq-binreader
```

Examples:

```bash
./target/release/lrs-postprocess postprocess data/cross3.ine data/cross3.ext --pretty > data/cross3-cert.json
./target/release/lrs-postprocess postprocess data/cross3.ine data/cross3.ext --pretty --k0 0 > data/cross3-cert.json
```

### Generate a binary certificate

```bash
./target/release/lrs-postprocess postprocess --bin data/cross3.ine data/cross3.ext > data/cross3-cert.bin
```

The binary certificate is intended to be loaded from Coq with `coq-binreader`.

## JSON certificate format

This excerpt from the certificate for `cross3` with `--k0 0` shows the first
vertex and the root.

```json
{
  "items": [
    {
      "incident": [0, 1, 2, 3],
      "vertex": {"num": ["1", "0", "0"], "den": "1"},
      "flag": [[2, 3, 0], [1, 2, 4]]
    }
  ],
  "root": {
    "root_index": 3,
    "perm": [0, 2, 1],
    "sep_vectors": [["1", "1", "0"], ["0", "-1", "-1"], ["-1", "-2", "1"]],
    "sep_normal_sets": [[2, 3], [0, 1, 2], [0, 1, 3]],
    "sep_indices": [1]
  }
}
```

Here `graph.lbl[3].simplex` is `[1, 2, 3]`, so `perm` gives the ordered
inequalities `[1, 3, 2]`. The other simplex at this vertex uses the second
vector (`sep_indices[0] = 1`, with zero-based indices).
`sep_normal_sets[j]` lists the global indices of the inequalities active at
the root whose normals have nonpositive dot product with `sep_vectors[j]`,
in increasing order. For example, with `--k0 1` the active indices are
`[0, 1, 4, 5]` and `sep_normal_sets[1]` is `[0, 1, 4]`.

## Binary certificate format

The binary certificate stores the same data as the JSON certificate, encoded
for `coq-binreader`. Products in the schema associate to the right.

```text
certificate := n_inequalities * dimension * inequalities * items * graph * geom * root

n_inequalities, dimension := Int63
inequalities := array (array BigZ * BigZ)
items        := array (incident * vertex * flag)
incident     := array Int63
vertex       := array BigZ * BigN
flag         := array Int63 * array Int63

graph        := adjacency * labels
adjacency    := array (array Int63)
labels       := array (simplex * owner)
simplex      := array Int63
owner        := Int63

geom := neighbors * geom_edge_sources * geom_edge_local_targets
neighbors, geom_edge_sources, geom_edge_local_targets := array (array Int63)

root            := root_index * (perm * (sep_vectors * (sep_normal_sets * sep_indices)))
root_index      := Int63
perm            := array Int63
sep_vectors     := array (array BigZ)
sep_normal_sets := array (array Int63)   # global inequality indices, zero-based
sep_indices     := array Int63
```

## Notes

The tool performs no check of its own: the certificate it writes is validated
by the verified checker (extracted to OCaml, or run inside Rocq), which is
where any inconsistency with the input H-representation is detected.

## License

CeCILL-B, see LICENSE.
