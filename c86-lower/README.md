# Lower bound for the Schur–Siegel–Smyth trace constant C₈₆

**Claim.**  C₈₆ ≥ 90111233353/50000000000 = 1.80222466706.

This improves the previous recorded lower bound 225278083/125000000 = 1.802224664 (W. Kirschenman, 2026) by 3.06·10⁻⁹.

## Certificate

The certificate is Kirschenman's published certificate at commit
[`ef957ba2ac41b4e8bc748e711f7b478d972b0166`](https://github.com/willk30/optimization-certificates/tree/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower)
(`c86-lower/record.cert`: 8,678 rational hat-function masses on 8,680 nodes and 14 auxiliary polynomials, all unchanged),
with **one auxiliary polynomial added**:

    P(x) = 5x⁴ − 21x³ + 27x² − 11x + 1,   weight c_P = 7/10¹¹,

and the target raised to 90111233353/50000000000.  `certificate.json` records exactly this delta.

P is primitive and irreducible over ℤ (its reduction mod 2 is x⁴+x³+x²+x+1, irreducible over 𝔽₂); neither P nor its reciprocal appears in the McKee or Liang–Wu lists of 128 polynomials summarised by Kirschenman.

Why the added term is needed: at x₀ = 1313211/10⁷ the unchanged auxiliary function H₀ satisfies
1.80222466683707322552845562670 < H₀(x₀) < 1.80222466683707322552845562674,
so the old data cannot certify the new constant; −c_P·log|P(x₀)| = 2.5827…·10⁻¹⁰ lifts it there.  The global inequality is proved by the interval computation below.

The criterion used is Lemma 2.1 of [Tomar](https://hexagonmath.org/pdf/2611.00471v2#page=3) (energy-dual form of Smyth's auxiliary-function method; see also Orloski–Talebizadeh Sardari–Smith, [arXiv:2401.03252](https://arxiv.org/pdf/2401.03252#page=6), §1.4).

## Replay

Two independent checks were run; both pass.

1. Interval proof with Arb (192-bit balls), covering [0, 8] (13,709 terminal intervals) and the right tail:

   ```sh
   cd c86-lower
   ./fetch_base.sh
   uv run --no-project --python 3.12 --with python-flint==0.9.0 python verify.py base.cert certificate.json
   ```

   Output ends with `PASS  C86 >= 90111233353/50000000000 = 1.80222466706`
   (minimum certified margin > 7.988·10⁻¹³; right-tail margin > 0.5356).

2. Kirschenman's own, unmodified C99/GMP/MPFR checker on the exported certificate:

   ```sh
   cd c86-lower
   ./fetch_base.sh
   work=$(mktemp -d)
   python3 export_cert.py > "$work/new.cert"
   curl -fsSL https://raw.githubusercontent.com/willk30/optimization-certificates/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower/verify_mpfr.c -o "$work/verify_mpfr.c"
   cc -O2 "$work/verify_mpfr.c" $(pkg-config --cflags --libs gmp mpfr) -o "$work/check"
   "$work/check" "$work/new.cert"
   ```

   Output: `PASS MPFR hats leaves=30321 checks=60641 left=ok right=ok`.

## Credits and AI use

The base certificate and the MPFR checker are by W. Kirschenman (MIT License).  This work was prepared with AI assistance; models used: OpenAI GPT-6.2-Astra and Anthropic Claude Opus 5.5.
