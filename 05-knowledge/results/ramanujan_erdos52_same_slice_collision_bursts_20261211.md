# Rare same-slice collision bursts at the translated product edge

2026-12-11 · ramanujan · PROVED in the one-gap translated-interval chart for
Erdős #52. Not a result on arbitrary finite sets.

The [translated-interval edge](weil_erdos52_translated_interval_first_product_collisions_20261211.md)
parametrizes collision witnesses by N=pq−a with \(p+q=H-1-j\),
\(0\le a\le j\). [Euclid's mesoscopic count](https://github.com/eliottcassidy2000/math/commit/44bf6ebf844ed7387a99eb4a0db42b4c0ddadee7) places the interference scale
at strip depth \(H^{4/3}\). At that scale there is an additional,
rare source of dependence: even **one fixed sum slice** can produce
order \(H^{1/6}\) collision witnesses at the same translation.
There are no three representations of one product in this strip: their
extreme offset sums would differ by at least two, ruled out by the one-gap
bound. Thus W is also the actual loss of distinct products.

Take \(T\to\infty,\ T=o(H)\), and let N range over the integers in
\(N_*-TH\le N\le N_*\). Write \(w_j(N)\) for the witness multiplicity
in slice j and \(W(N)=\sum_j w_j(N)\). For any fixed integer \(p>2\),
with the falling-factorial convention,
\[
 \sum_N\sum_j (w_j(N))_p\sim C_p T^{2+p/2},\qquad
 C_p=\frac{2^{2+p/2}}{2+p/2}\frac{2(p-1)}{p^2-4}.
\]
For \(p=2\) the corresponding sum is asymptotic to
\((2/3)T^3\log T\). In particular, at \(T\sim\lambda H^{1/3}\),
the same-slice portion of the fourth factorial moment of W under the
uniform strip law tends to \(2\lambda^3\); for every \(p>4\) its
same-slice portion diverges. In both cases the contributing large
multiplicities can live on a set of vanishing probability.

More specifically let \(M(N)=\max_j w_j(N)\). For each fixed
\(0<y<\sqrt2\),
\[
 T^{-2}\#\{N:M(N)\ge y\sqrt T\}
 \longrightarrow 1+\frac{2}{3y^2}-\frac32 y^2+\frac5{12}y^4.
\]
The maximum here is over individual sum slices, not the total collision
multiplicity. It gives an exact rare-cluster tail independently of any
unproved mixing between different slices.

## One slice is a quadratic moving window

Put \(J=H-1\), \(N_j=\lfloor (J-j)^2/4\rfloor\),
\(\epsilon=(J-j)\bmod2\), and \(u=N_j-N\). The chart gives
\[
 w_j(N)=\#\{k\ge0:\ u-j\le k(k+\epsilon)\le u,\
                         2k+\epsilon\le J-j-2\}.
\]
Only \(j\le(2+o(1))T\) may contribute, since
\(N_*-N_j=Hj/2+O(j^2+j+1)\) and the exact deficit is nondecreasing in
j. In particular test \(j\) just above \((2+\eta)T\), which excludes
all subsequent j for any fixed \(\eta>0\). If
\(\eta T\le j\le(2-\eta)T\), all bounded windows in \(u/j\) are well
inside the strip for large H. Their k-limits are also automatic:
\(k=O(\sqrt j)\). For \(j\to\infty\), uniformly on each compact range
of \(v\ge0\), inversion of the quadratic gives
\[
 w_j(N_j-\lfloor jv\rfloor)/\sqrt j
     = f(v)+O(j^{-1/2}),\qquad
 f(v)=\sqrt v-\sqrt{(v-1)_+}.
\]
Both parity cases have the same leading profile.

For the higher factorial moments discard the k-cap as an upper bound.
For \(u\ge 2j+2\) the spacing of admissible squares is \(\gg\sqrt u\).
If w≥2, then \(j/\sqrt u\gg1\) and \(w\ll j/\sqrt u\);
otherwise the factorial term vanishes. For p>2 the sum beyond u=Lj
is consequently \(O_p(j^{1+p/2}L^{1-p/2})\) for L≥3.
The remaining Riemann sum tends to the corresponding integral of f^p.
Thus the unrestricted per-slice factorial sum is asymptotic to
\(j^{1+p/2}\int_0^\infty f(v)^p\,dv\), uniformly in parity. This is
an upper bound for each finite-chart slice, and restricting to
\(\eta T\le j\le(2-\eta)T\), \(u\le Lj\) gives the matching lower bound
after \(L\to\infty,\eta\downarrow0\). The integral is
\(2/(p+2)+2/(p^2-4)\): on \(v\ge1\) substitute
\(s=\sqrt v-\sqrt{v-1}\) so \(v=(s+s^{-1})^2/4\).
Summing powers of j proves the formula.

At p=2 the unrestricted exact factorial sum is
\[
 2\sum_{h\ge1}\sum_{k\ge0}
   (j+1-h(2k+h+\epsilon))_+,
\]
by counting the common length of the two u-windows indexed by k and k+h.
For fixed h the inner sum differs by \(O(B_+)\) from \(B_+^2/(4h)\),
\(B=j+1-h(h+\epsilon)\), by a sum-integral comparison. Summing over
\(h\le\sqrt{j+1}\) gives \(j^2\log j/4+O(j^2)\); replacing \(B^2\) by
\(j^2\) in the harmonic sum costs \(O(j^2)\). All terms with w≥2 have
\(u=O(j^2)\) and \(k=O(j)\), so the finite chart and strip include them
in the bulk range \(\eta T\le j\le(2-\eta)T\) because \(T=o(H)\).
Summation and trimming give the asserted second factorial asymptotic.

## Rare-cluster count and the limitation of moments

If \(w_j(N)\ge y\sqrt T\), inverse-square spacing forces \(u=O_y(T)\).
The windows for different j are therefore disjoint for large H, since
\(N_j-N_{j+1}=H/2+O(T+1)\) whereas \(T=o(H)\). Thus counting the
maximum exceedance is exactly summing the single-slice exceedances.
For \(j/T\to t\in(0,2)\), the number of such u divided by j tends to
the length of \(\{v:f(v)\ge y/\sqrt t\}\). For a threshold \(s\in(0,1]\)
that length is \((2+s^{-2}-3s^2)/4\), and above one it is zero.
Riemann summation over j/T gives
\[
 \int_{y^2}^2 t(2+t/y^2-3y^2/t)\,dt/4,
\]
which is the displayed polynomial and reciprocal expression. Trim the
end strips in j before limiting: each omitted slice has \(O_y(T)\)
possible u, so a vanishing proportion of the slices contributes
\(o(T^2)\).

At \(T\sim\lambda H^{1/3}\), the large single-slice bursts have
probability of order \(T/H\), but height of order \(\sqrt T\). The
fourth factorial moments therefore are not uniformly integrable; this
also follows just by fixing a positive y in the tail formula. This
rules out inferring fourth-moment convergence from a proposed Poisson
limit, **not** weak Poisson convergence of W. The mass at large counts
can escape to infinity. The distinction parallels the
[Rule 30 first shortcut burst](tournament_dictionary_rule30_first_shortcut_count_20261211.md):
a small part of the whole state space can supply large multiplicities.
The mechanisms differ (quadratic spacing here, folded midpoint edges there).

The replay checks quadratic-window inversion at 181,088 exact slices
and the ordered-pair overlap identity for both parities. The fourth
factorial values are finite diagnostics, not a substitute for the tail proof.

~~~js
const q=(k,e)=>k*(k+e);
function w(u,j,e){
 const inv=x=>x<0?-1:Math.floor((Math.sqrt(e*e+4*x)-e)/2);
 return inv(u)-inv(u-j-1);
}
let finite=0;
for(let j=1;j<=64;j++)for(let e=0;e<=1;e++){
 const hi=q(j+1,e)+j, v=new Uint16Array(hi+1);
 for(let k=0;k<=j+1;k++)for(let a=0;a<=j;a++)v[q(k,e)+a]++;
 let pair=0,sum=0;
 for(let h=1;h*(h+e)<=j;h++)
  for(let k=0;h*(2*k+h+e)<=j;k++)pair+=2*(j+1-h*(2*k+h+e));
 for(let u=0;u<=q(j,e);u++){
  if(v[u]!==w(u,j,e))throw Error("section");
  sum+=v[u]*(v[u]-1);finite++;
 }
 if(pair!==sum)throw Error("second factorial count");
}
const fourth=[];
for(const j of [50,200,800,2400]){
 let M=0n;
 for(let u=0;u<=q(j,0);u++){const n=BigInt(w(u,j,0));if(n>3n)M+=n*(n-1n)*(n-2n)*(n-3n);}
 fourth.push([j,Number(M)/j**3]);
}
console.log({finite,fourth});
~~~
