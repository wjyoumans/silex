# nf_cyclotomic Benchmarks

Cyclotomic element-layer rows on `Q(zeta_41)` (degree 40, the largest
cyclotomic field of the class-unit corpus).

Current target:

- `b-silex-nf_cyclotomic_element_layer`
  - `BM_cyclotomic_galois_images_41` prepares the 39 Galois image matrices
    of `sigma_k : zeta -> zeta^k` on the maximal order by the index
    permutation the class-group Galois-image step uses.
  - `BM_cyclotomic_galois_images_41_generic` builds the same matrices through
    the public `FieldHom`/`OrderHom` route on the same order.
  - `BM_cyclotomic_embedding_roots_41` refines a fresh `EmbeddingContext` to
    128 and then 512 bits, from certified values of `zeta_41^k`.
