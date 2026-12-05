# Positive coherent information for a thermal qubit channel

**Erno Pirinen · Independent researcher · 2 December 2026**

This calculation answers a question left open in my earlier work at the same
channel parameters. That paper found positive one-use private information
while the maximum forward coherent information over all one-qubit inputs was
zero. A specific input spanning 29 uses gives a strictly positive rate.
The full capacity and the bosonic case of PC-000249 remain open.
[Earlier paper, proof, and code](https://ernopirinen.com/research/thermal-private-information/)
· [OpenRSI problem PC-000249](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000249)

![Two-panel comic strip titled "Alice, Bob & Friends: 29-Use Thermal Qubit Witness": Panel 1 (1 CHANNEL USE) shows Alice sending a single qubit into a thermal qubit tube (gamma = 0.49, N = 0.01) heated by Maxwell's Demon while Bob sweats at I_c = 0 and Eve remarks that single-use coherent information is zero; Panel 2 (29 CHANNEL USES!) shows Alice and Charlie sending a linked 29-use entangled qubit chain through the same channel, startling Maxwell's Demon while Bob points at I_c / 29 approx 3.42 x 10^-6 bits/use > 0 and Victor holds a certified checkmark clipboard noting the PC-249 partial result while full capacity stays open.](comic/thermal-qubit-capacity-witness.png)

*AI-generated illustration of the result (not part of the paper) — see [OpenRSI problem PC-000249](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000249) and the [earlier one-use paper](https://ernopirinen.com/research/thermal-private-information/).*


At damping probability $\gamma=49/100$ and bath excited-state probability
$N=1/100$, the memoryless qubit generalized amplitude-damping channel has an
exploratory 29-use coherent-information witness with certified rate

$$
3.42358497561649\times10^{-6}
< I_c/29
< 3.42358497561650\times10^{-6}
\qquad \text{bits per use}.
$$

The quantum coding theorem therefore gives unassisted quantum capacity
strictly above $3.4235\times10^{-6}$ qubits per use at this parameter point.
The package also certifies a 16-use companion and separately evaluates the
published Bhalerao–Leditzky code pair, normalized from its printed decimals.
All three evaluations concern finite-block lower bounds for the same qubit
channel.

## Reproduce the certificate

Use Python 3.10 or later and install the pinned Python-FLINT dependency.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The verifier runs offline after installation. It recomputes every block from
the exact inputs at a default working precision of 384 bits. The final
certificate line for each case reads

```text
Certified 3.42358497561649e-6 < Ic/29 < 3.42358497561650e-6 bits/use.
Certified 3.88913436535898e-7 < Ic/16 < 3.88913436535899e-7 bits/use.
Certified 2.83070412906070e-6 < Ic/25 < 2.83070412906071e-6 bits/use.
```

Use `python verify.py --bits 512` for a higher-precision check.
The `--case` option selects `mirror-29`, `mirror-16` or
`published-25`. If a certificate check fails, the program exits with
a nonzero status and reports the failed check.

## Channel and input

Write $u=\gamma N$ for the excitation probability from $|0\rangle$ and
$d=\gamma(1-N)$ for the decay probability from $|1\rangle$. In the
computational basis, the channel acts linearly on a matrix $X$ as

$$
\mathcal N(X)=
\begin{pmatrix}
(1-u)X_{00}+dX_{11} & \sqrt{1-\gamma}\,X_{01}\\
\sqrt{1-\gamma}\,X_{10} & uX_{00}+(1-d)X_{11}
\end{pmatrix}.
$$

The survival parameter is $\eta=1-\gamma=51/100$. Each input is an
incoherent mixture of two tensor powers,

$$
\rho_{A^k}=\sum_{i\in\{+,-\}} w_i (|v_i\rangle\langle v_i|)^{\otimes k}.
$$

Bhalerao and Leditzky study this nonorthogonal repetition code family,
including for generalized amplitude damping. Their mirror-like complex
pair motivates the real mirror family used in the two witnesses here.
[Improving quantum communication rates with permutation-invariant codes](https://arxiv.org/abs/2508.09978).

- **Exploratory 29-use witness.** Use $v_\pm=\sqrt{1-h}\,|0\rangle\pm
  \sqrt{h}\,|1\rangle$ with exact excited-state weight $h=22/25$ and
  equal mixture weights $w_+=w_-=1/2$.
- **16-use companion.** Use the same mirror form with $h=3/4$,
  $w_+=1/4$ and $w_-=3/4$.
- **Published pair, 25-use comparison.** Use the vectors
  $(0.2960-0.2620i,\ 0.9186)^\mathrm{T}$ and
  $(-0.2971+0.2634i,\ 0.9178)^\mathrm{T}$.
  Interpret the printed decimal components as exact rational numbers,
  normalize each vector to unit Euclidean norm, and use equal weights.
  The certified rate applies to this normalized rounded pair at the
  channel parameters above. [Bhalerao and Leditzky, §5.3, equations (5.38)–(5.40)](https://arxiv.org/html/2508.09978v1#S5.SS3).

### Coherent information

A two-dimensional reference $R$ with orthonormal states $|+\rangle_R$ and
$|-\rangle_R$ gives the purification
$|\Psi\rangle_{RA^k}=\sum_i\sqrt{w_i}|i\rangle_R|v_i\rangle^{\otimes k}$.
Let $M_{ij}=\mathcal N(|v_i\rangle\langle v_j|)$. The output on $RB^k$
has reference-indexed blocks $\sqrt{w_iw_j}M_{ij}^{\otimes k}$, while
$\rho_{B^k}=\sum_i w_i M_{ii}^{\otimes k}$. A Stinespring isometry for
each use yields a pure joint state on $RB^kE^k$, so
$S(E^k)=S(RB^k)$ and $I_c=S(B^k)-S(RB^k)$, with base-2 entropies.

## Block construction

For $r=0,\ldots,\lfloor k/2\rfloor$, put $m=k-2r$. The qubit Schur–Weyl
decomposition gives the action of $M^{\otimes k}$ on this sector as

$$
D_r(M)=(\det M)^r\,\operatorname{Sym}^{m}(M),\qquad
\mu_r=\binom{k}{r}-\binom{k}{r-1},
$$

where $\mu_r$ is the multiplicity and $\binom{k}{-1}=0$. The
$\operatorname{Sym}^{m}$ factor has dimension $m+1$, and each
antisymmetric pair contributes a scalar determinant via the action on
$\wedge^2\mathbb C^2$. For $r\le k/2$, the computational basis of
weight $r$ has $\binom{k}{r}$ vectors and receives one weight-$r$
dimension in each copy of every sector indexed by $0,\ldots,r$. Taking
successive differences gives $\mu_r$.

In the orthonormal Dicke basis of $\operatorname{Sym}^{m}$, a basis
vector of weight $a$ is the sum of all length-$m$ bit strings of that
weight divided by $\sqrt{\binom ma}$. For row weight $a$ and column
weight $b$, count the $j$ shared ones of a row and column string. This
gives

$$
[\operatorname{Sym}^{m}(M)]_{ab}=
\sqrt{\frac{\binom ma}{\binom mb}}
\sum_{j=\max(0,a+b-m)}^{\min(a,b)}
\binom aj\binom{m-a}{b-j}
M_{00}^{m-a-b+j}M_{01}^{b-j}M_{10}^{a-j}M_{11}^{j}.
$$

With this common basis, the receiver block in sector $r$ is
$\sum_i w_i D_r(M_{ii})$. The joint block has entries in reference
indices $i,j$ equal to $\sqrt{w_iw_j}D_r(M_{ij})$. Each block occurs
$\mu_r$ times. For either state, a block eigenvalue $\lambda$
contributes $-\mu_r\lambda\log_2\lambda$ to its entropy.

## Numerical checks

The verifier encloses the inputs, matrix entries, eigenvalues and entropies
with FLINT ball arithmetic. For each block it requires the certified Rump
eigensolver to return the full count of disjoint real eigenvalue intervals
in $(0,1)$. It checks that the eigenvalue sum agrees with the block trace
and that the multiplicity-weighted matrix and spectral traces both enclose
one. It also checks the weighted dimensions and the reference and receiver
marginals. The final comparison requires the entire rate enclosure to lie
between the stated decimal bounds.

For separate two-use checks, the verifier constructs the purified inputs for
the companion and the published pair in the computational basis and applies
all 16 products of the four single-use Kraus operators. It checks Kraus
completeness and compares both full output spectra and entropies with their
Schur calculations. It also checks the normalized Dicke projections through degree three and the
two-qubit singlet sector against explicit tensor powers.

## References

- OpenRSI-Physics, [PC-000249, Unassisted quantum capacities of qubit and bosonic thermal attenuators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000249).
- Sujeet Bhalerao and Felix Leditzky, [Improving quantum communication rates with permutation-invariant codes](https://arxiv.org/abs/2508.09978), §§2.2, 3.5, 4.3 and 5.3.
- FLINT, [Certified eigenvalue enclosures](https://flintlib.org/doc/acb_mat/eigenvalues.html).

## Research and software credits

Erno Pirinen directed this investigation and takes responsibility for the submission. The
calculation uses the nonorthogonal repetition-code family of Sujeet Bhalerao and
Felix Leditzky. The 25-use comparison evaluates their published input at the
parameters of this study. The 29-use input was selected in an exploratory search
within that family. The finite calculations establish achievable lower bounds.

AI tools used in the research and verification included OpenAI GPT-6.2,
Anthropic Claude (5.5 and 5.2), and Google Gemini 4. The two independent research implementations compared the registered
16-use witness. The standalone verifier computes all three cases from their
inputs. The published results are model calculations.

Code is licensed under Apache-2.0. Text is licensed under CC BY 4.0.
[Code license](LICENSE-CODE.txt) · [Text license](LICENSE-TEXT.txt)
