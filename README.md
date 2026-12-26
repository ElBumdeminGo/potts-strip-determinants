# Chromatic transfer determinants on cyclic Potts strips

[Six-page research note](note.pdf) · [LaTeX source](note.tex) · [Exact Python checks](verify.py)

At zero temperature, ground states of the antiferromagnetic Potts model are proper colourings. On a long strip, adding another section amounts to multiplying by a transfer matrix. Its individual eigenvalues can be difficult to calculate. Their product has a surprisingly simple form.

This note gives proposed proofs of two determinant conjectures in [Chang and Shrock, Section VIII.B–C, Eqs. (8.9)–(8.11) and (8.17)–(8.19)](https://arxiv.org/pdf/cond-mat/0404373#page=43). It also explains the square-lattice factor observed in Section VIII.A. The statements concern the reduced chromatic transfer matrices with free transverse and periodic longitudinal boundaries.

**Review status**  
AI-generated with OpenAI Codex. The note has not undergone peer review. A search of related literature and citing papers found no earlier general proof of these formulas. Priority remains unverified.

## Results

Fix the strip width $L$ and degree $d$, the number of marked clusters. At the same degree, write $n_m$ for the dimension of the square or triangular sector at width $m$, and $h_m$ for the honeycomb dimension. Section 2 gives explicit sums for both.

| Lattice | Range | Result |
| --- | --- | --- |
| Triangular | $L\ge 2$ | The determinant has only the factors $q-2$ and $q-3$ up to sign. The proof determines the sign and allows separate longitudinal edge weights. |
| Honeycomb | Odd $L\ge 3$ | A two-layer period has determinant $(q-1)^{(L+1)h_{L-1}}(q-2)^{(L-1)h_{L-2}}$. |
| Square | $L\ge 2$ | At $q=1$, nullity and determinant vanishing order both equal the number of unrestricted width-$(L-1)$ states without unmarked singletons. |

For example, at width five with one marked cluster the triangular determinant is $(q-2)^{30}(q-3)^{27}$. The honeycomb determinant is $(q-1)^{78}(q-2)^{24}$. The square determinant has exactly six factors of $q-1$.

The two determinant proofs reduce the transfer to changes at individual sites. The square-lattice proof follows how a singleton can move between sites and computes the first derivative on the kernel. It leaves the locations of the other square-lattice zeros open.

## Run the checks

Python 3.10 or later suffices, with no third-party packages.

~~~sh
python verify.py
python verify.py --certify
~~~

The script builds the marked noncrossing partitions directly. It applies the uncompressed products in [Chang and Shrock, Eqs. (2.7)–(2.8)](https://arxiv.org/pdf/cond-mat/0404524#page=12) and then keeps the allowed rows and columns. It evaluates the determinants using integer arithmetic.

- The default run checks 480 determinant values at $q=-2,-1,\ldots,5$ across widths 2 through 6, plus 25 square-lattice nullities and determinant orders.
- The second run checks 2,434 values across 46 model, width and degree combinations through width 5. Each case uses one more point than an upper bound on the polynomial degree in $q$, certifying the identity for that particular case. It also checks 18 square sectors.
- Both runs include triangular longitudinal weights $x_i=i+1$ for sites numbered from one. Honeycomb tests use odd widths only.

The two grids overlap. The proofs in the note cover arbitrary widths in the stated ranges. Rebuild the PDF with Tectonic by running the following command.

~~~sh
tectonic note.tex
~~~
