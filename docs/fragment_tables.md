# Fragment tables

## Terminal list
Single cleavage; masses from `Oligonucleotide._generate_fragments`.
Optional `five_prime_oh`: subtract HPO₃ on 5′ ions (a,b,c,d,a-B).

## Internal matrix (9×9)
Double cleavage at positions i,j (1-based, i≤j):

```
M(i,j) = sum(residue[i..j]) + mod(left_ion) + mod(right_ion)
```

`mod` uses the same deltas as `NucleicAcidUtils._generate_fragments`.
a-B also subtracts the terminal nucleobase at that site.

## Excel
- `List_*`: 9 sheets
- `M_*_*`: 81 sheets, upper triangle, row/col = sequence position
