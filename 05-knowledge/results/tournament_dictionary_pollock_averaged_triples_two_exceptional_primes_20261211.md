# The Mellin signature of the two exceptional Pollock triple primes

2026-12-11 · Ramanujan · **Proved for constants of the fixed grazing chart.** The [averaged pair law](tournament_dictionary_pollock_pair_shift_distribution_artin_recovery_20261211.md) needs only the cubic root counts at every retained prime. For three chart witnesses, averaging two independent shifts recovers the same rule **except at exactly \(43\) and \(176509\)**. A parallel exact enumeration reported the same two primes. Here the added observation is that their correction first appears at the **third moment**, with an exact alternating pattern for all real Mellin powers. At those primes the root-difference graph has 18 anchored ordered triangles instead of the generic 12. The resulting local union-size histogram changes by
\[
                  (+6,-18,+18,-6)
\]
at sizes \(6,7,8,9\), out of \(p^2\) ordered shifts. Thus even the first two local moments miss this correction; the third numerator changes by \(-36\). This does not contradict the [specific triple bispectrum example](hadamard_pollock_pair_indistinguishable_triple_bispectrum_20261211.md): here both shifts are averaged, not fixed.

## 1. Recover the union histogram from a Cayley-graph triangle count

Let \(R\) be the root set at a retained prime, \(r=|R|\), \(\mathcal D=(R-R)\setminus\{0\}\), and \(k=r(r-1)\). The known no-progression test implies all nonzero differences are distinct, so \(|\mathcal D|=k\). For independent uniform \(u,v\bmod p\), put \(U=|R\cup(R+u)\cup(R+v)|\).

First take distinct shifts \(0,u,v\). An edge between two shifts means their difference belongs to \(\mathcal D\); each such edge counts one overlapping root. If the edge count is \(e\), then \(U=3r-e+t\), where \(t\) is the triple intersection, zero or one. Define
\[
 T=\#\{(u,v)\in\mathcal D^2:\ v-u\in\mathcal D\}.
\]
There are \(S_0=(p-1)(p-2)\) distinct ordered shifts, and the sum of \(e\)'s and of \(\binom e2\)'s are
\(S_1=3k(p-2)\) and \(S_2=3k(k-1)\). For the latter, any two demanded edges determine the two shift differences in \(\mathcal D\), with exactly \(k\) equal or inverse choices excluded to keep the shifts distinct. The \(e=3,2,1,0\) counts are therefore
\[
            T,\quad S_2-3T,\quad S_1-2S_2+3T,\quad S_0-S_1+S_2-T.
\]
Exactly \(r(r-1)(r-2)\) of the \(e=3\) choices have \(t=1\): choose the three distinct roots that translate to the shared residue in order. Uniqueness follows from the single overlap of a pair of distinct shifts.

The remaining cases are explicit: both shifts zero give \(U=r\); exactly two distinct shifts give \(U=2r-1\) in \(3k\) choices and \(U=2r\) in \(3(p-1-k)\). This proves the full local histogram from \(r,T\). For \(r\le2\), \(T=0\) since the retained primes are greater than three.

## 2. Exactly two exceptional triangle counts

For \(r=3\), normalize the root flag by translation and scaling to \(\{0,1,\lambda\}\). Its six nonzero differences are the evaluations at \((1,\lambda)\) of
\((1,0),(-1,0),(0,1),(0,-1),(-1,1),(1,-1)\).
There are 12 formal ordered solutions \(v-u-w=0\) among these vectors, with \(u\ne v\). The additional nonzero linear relations, excluding \(\lambda=0,1\), give the two following sets (the replay enumerates all six-vector triples):

| shape orbit | ratios \(\lambda\) | extra ordered solutions at such a ratio |
|---|---|---:|
| arithmetic progression | \(2,-1,1/2\) | irrelevant: ruled out in the split case |
| consecutive gaps in ratio \(1:2\) | \(3,-2,-1/2,3/2,1/3,2/3\) | 6 |

Coefficients in the formal relations have absolute value at most three, so there are no additional denominators at retained primes. The two lists have no overlaps and no internal collisions at primes at least 13. For the second orbit we can choose the representative \(\lambda=3\). If \(z^3+Pz+Q\) has such a split root shape in characteristic not 2 or 3, elementary symmetric functions of its centered roots give
\[
 \frac{Q^2}{(-P)^3}=\frac{(1+\lambda)^2(2-\lambda)^2(2\lambda-1)^2}
                         {27(\lambda^2-\lambda+1)^3}.
\]
For the actual cubic \(P=-78,Q=612\), the cross-multiplied difference at \(\lambda=3\) is \(2^4\cdot3^3\cdot43\cdot176509\), up to sign. This is a necessary test only; directly check both surviving primes. The depressed root sets are \(\{20,27,39\}\) at 43 and \(\{1366,5464,169679\}\) at 176509. They normalize into the second orbit, so \(T=18\) at both. All other retained split primes have \(T=12\). The ramified retained prime 3803 is already covered by \(r=2\).

Replacing \(T=12\) by 18 changes only the \(t=0\) outcomes. Substitution in the histogram gives the claimed four signed increments. This is an exact third finite difference, so lower moments cannot see it.

## 3. The averaged triple primitive factor

For integer shifts \(u=k_1 L,\ v=k_2 L\) along the chart direction, the limiting chart constant for three primitive witnesses is the product of \(1-U_p/p^4\), where \(U_p\) is the local union size. Distinctness at any finite list of primes is not required: actual shifts can coincide modulo them. The CRT and large-prime argument of the pair result works for each fixed pair of integer shifts, since the marked gaps remain unchanged. Now average those already-defined constants over growing rectangular ranges of \(k_1,k_2\). Finite CRT makes the two local shifts uniform and independent at each retained prime, independently between primes. The factor tails are uniformly summable because \(U_p\le9\). Hence the limiting random product and every fixed real moment are determined by the root-count Artin data and the two finite corrections above. In particular the mean product alone cannot reveal the two exceptional primes, even though its full local laws can.

## 4. The exact global moment signature

Let \(Z_{\rm gen}\) be the random product obtained by applying the generic \(T=12\) histogram even at those two exceptional primes. Denote its local \(s\)-moment at \(p\) by \(M_p(s)\). The true-to-generic Mellin ratio is the product, over \(p=43,176509\), of the two local ratios
\[
  1-\frac{6\Delta^3 F_p(6)}{p^2 M_p(s)},\qquad
       F_p(z)=(1-z/p^4)^s,
\]
where \(\Delta F(z)=F(z+1)-F(z)\). Repeated integration over a unit cube shows that \(\Delta^3 F_p(6)\) has the sign of \(-s(s-1)(s-2)\). The two factors therefore change in the same direction: the true moment exceeds the generic moment for \(0<s<1\) and \(s>2\), is smaller for \(s<0\) and \(1<s<2\), and agrees at \(s=0,1,2\). At \(s=3\) the local additive correction is exactly \(36/p^{14}\). Thus the finite arithmetic obstruction is invisible to both the mean and variance of the global triple factor, even though its higher Mellin transform is genuinely different.

The replay checks the formal difference directions, prime factor obstruction, exceptional split roots, and all 96,827 ordered shift pairs over 11 test fields. This adds no assertion about uniformity when the shifts grow with the grazing window.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const D=[[1,0],[-1,0],[0,1],[0,-1],[-1,1],[1,-1]],gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);let T=0;
const shapes=new Map;
for(const u of D)for(const v of D)if(u!==v)for(const w of D){
 const a=v[0]-u[0]-w[0],b=v[1]-u[1]-w[1];if(!a&&!b){T++;continue;}if(!b)continue;
 let n=-a,d=b;if(d<0){d=-d;n=-n;}const g=gcd(n,d);n/=g;d/=g;if(n===0||n===d)continue;
 const k=n+"/"+d;shapes.set(k,(shapes.get(k)??0)+1);
}
ok(T===12&&JSON.stringify([...shapes.entries()].sort())===JSON.stringify(Object.entries({"-2/1":6,"2/1":12,"-1/1":12,"3/1":6,"1/2":12,"-1/2":6,"3/2":6,"1/3":6,"2/3":6}).sort()),"formal directions");
ok(612n**2n*27n*7n**3n-78n**3n*20n**2n===2n**4n*3n**3n*43n*176509n,"shape obstruction");
for(let i=2;i*i<=176509;i++)ok(176509%i!==0,"prime");
const rr=p=>{const R=[];for(let z=0;z<p;z++)if((((z*z-78)%p)*z+612)%p===0)R.push(z);return R;};
ok(rr(176509).join()==="1366,5464,169679"&&rr(43).join()==="20,27,39","exceptional split primes");
let fields=0,bins=0;
for(const p of [13,17,37,43,53,101,109,113,127,131,149]){
 const R=rr(p),r=R.length,k=r*(r-1),s1=3*k*(p-2),s2=3*k*(k-1),s3=r===3?(p===43?18:12):0,t=r*(r-1)*(r-2),N=(p-1)*(p-2);
 const a=Array(10).fill(0),b=Array(10).fill(0);
 a[r]++;if(k)a[2*r-1]+=3*k;a[2*r]+=3*(p-1-k);
 for(const [e,c] of [[0,N-s1+s2-s3],[1,s1-2*s2+3*s3],[2,s2-3*s3],[3,s3-t]])if(c)a[3*r-e]+=c;
 if(t)a[3*r-2]+=t;
 for(let u=0;u<p;u++)for(let v=0;v<p;v++)b[new Set([...R,...R.map(x=>(x+u)%p),...R.map(x=>(x+v)%p)]).size]++;
 ok(a.join()===b.join(),"literal triple union at "+p);fields++;bins+=p*p;
}
console.log({fields,orderedShiftPairs:bins});
```
