# Signed Third Autocorrelation Constant: C_1d <= 1.451299567136533589

Exact zero-float certificate proving

$$C_{1d} \le 1.451299567136533589$$

via a 4-cell integer patch applied to `[NW2026-1dB]` on $N = 13{,}107{,}200$ equal cells on $[-1/4, 1/4]$, strictly improving `[NW2026-1dB]` ($1.451299567136535138^*$) by $1.54846 \times 10^{-15}$.

## 4-Cell Integer Patch

Applied directly to the `[NW2026-1dB]` witness (SHA-256 `b9bdb0d2bd14186d602d76b41b929155ae1c70057f5811cdb50011858fbe9508`):

- `w[1894400] -= 2425`
- `w[3532800] -= 9761`
- `w[3840000] -= 1720`
- `w[4147200] -= 1094`

Total mass shift $\Delta S = -15{,}000$, yielding:

- Patched witness SHA-256: `e1b1cc5f1aa6a8e1e9672c9c0ac00e95f5d0949f213b2d1c5cd9d3f569bac435`
- Exact signed mass $S = 224818210567588281312$
- Exact maximum absolute self-convolution coefficient $M = 2798208794857213495182044494273818$ (positive, at interior knot $k = 3574663$)
- Exact ratio $2 N M / S^2 = 1.451299567136533588656247746\ldots < 1.451299567136533589$.

## Verification

1. Full-scan zero-float 3-prime 60-bit NTT/CRT (`verify_c1d_ntt.c`, product $> 2^{178}$) scans all $2N - 1 = 26{,}214{,}399$ interior knots.
2. Independent zero-float Python verifier (`python3 -W error verify_c1d.py`) verifies exact rational arithmetic, patch conservation, `[NW2026-1dB]` calibration, `6/6` planted-error negative controls, and (with `--witness`) direct $O(N)$ integer summation of $(w \star w)[k]$.
