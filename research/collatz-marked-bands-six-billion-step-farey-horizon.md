# A 6.58-billion-step certified Collatz band-word horizon

This extends the [marked multiband compiler](https://github.com/eliottcassidy2000/math/commit/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8) without replacing its exact +1 terms by an assumption. For every actual accelerated odd trajectory with all visited odd sites at least 2^64, a prescribed dyadic-band word of length

    L ≤ 6,586,818,669

allows only the L+1 ideal mechanical halving words. This holds for arbitrary named bands, not just one band. It is a necessity certificate; not all ideal words need be attained by integer seeds at that fixed height. The scale threshold 2^64 is the explicit one used by [Banthia's cycle project](https://github.com/anotb/collatz-density/blob/main/cycles/README.md).

## Only upper rational approximants can disorder the phase flags

Put beta=log_2 3, and define beta_m=log_2(3+1/m). Mark the bands with base m and let H_q be the number of halvings over the last q odd steps. As in the earlier compiler, the actual terminal angle theta gives

    H_q = band_(L-q)-band_L + ceil(q beta + E_q - theta),

where E_q is the sum of the real log_2(1+1/(3x)) corrections over the last q sites. Crucially

    0 ≤ E_j-E_i ≤ (j-i)(beta_m-beta)   for j>i.

To keep every threshold below 1 it suffices that beta_m<ceil(d beta)/d for d≤L. The same one-sided bound preserves the ordering of all the nominal fractional thresholds: if i<j and frac(j beta)<frac(i beta), the distance between the thresholds is exactly ceil((j-i)beta)-(j-i)beta. That distance dominates the extra rightward shift E_j-E_i. In the opposite order a rightward shift of the later threshold cannot spoil the order. Thus for *each* actual trajectory, the flags occur in the same order as the ideal ones; a phase in the corresponding ideal cell gives the same word. Notice why absolute minimum separation or a two-sided irrationality measure was wasteful: only rational values strictly above beta can cause the required inversion.

## Exact Farey certificate

At m=2^64, the first rational in the interval (beta,beta_m] in order of denominator is

    10439860591 / 6586818670.

Its two Farey parents are 9809721694/6189245291 and 630138897/397573379. They have determinant one; their mediant is the displayed fraction. The lower parent is below beta and the upper parent is above beta_m, so any rational in the interval has reduced denominator at least the mediant denominator. The mediant itself is strictly in the interval. For a larger m the interval only shrinks. This gives the certified horizon, without asserting an actual threshold inversion at the first excluded length.

The four strict real inequalities are certified with the same elementary atanh logs used in the [447-row replay](https://github.com/eliottcassidy2000/math/commit/9673692c1b680ae1bc8c866469b97e7b798bfd25). Use denominator S=10^80 and N=105 terms, at d=3 for log(2), d=2 for log(3), d=6m+1 for log(1+1/(3m)). With each term rounded down, add N units plus the ceiling of the tail bound 2S/[(2N+1)d^(2N-1)(d²-1)] to get the upper endpoint. Direct integer replay:

    const S=10n**80n,N=105n,m=2n**64n;
    function I(d) {
      let lo=0n;
      for(let j=0n;j<N;j++) lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));
      const a=(2n*N+1n)*d**(2n*N-1n)*(d*d-1n);
      return [lo,lo+N+(2n*S+a-1n)/a];
    }
    const [l2,u2]=I(3n),[l3,u3]=I(2n),[le,ue]=I(6n*m+1n);
    const a=9809721694n,b=6189245291n,c=630138897n,d=397573379n;
    const p=a+c,q=b+d;
    if(c*b-a*d!==1n)throw Error();
    if(!(a*u2<b*l3 && p*l2>q*u3 && p*u2<q*(l3+le) && c*l2>d*(u3+ue)))throw Error();

This is a direct reuse of the [signed-return Farey staircase](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2) in the band-word proof, rather than an unrelated appearance of the same convergents. The exact threshold sign survives from the source rail to the terminal phase. The next missing ingredient is a test for compatibility of overlapping mechanical charts in a very long primitive cycle; a finite horizon alone does not identify that chart globally.
