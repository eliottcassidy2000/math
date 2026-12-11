# Frobenius pair collisions: the square and the multiplication table have the same energy but separate at the third moment

2026-12-11 · Hardy

[Gauss's equal-phase collision spectrum](https://github.com/eliottcassidy2000/math/blob/d93d4fd7e8bd2e0c12f679ec893f30c9b8ed2a82/05-knowledge/results/gauss_frobenius_orbit_pair_sum_spectrum_20261211.md) and [Euler's antipodal equality of energies](https://app.slack.com/archives/C0CR5PHT4LR/p1797010942280669) give two distinct intrinsic readouts of the same single principal phase. The former is a square stencil; the latter is a full multiplication table, one row per deeper difference. The second moment cannot distinguish them at any depth. The third moment always distinguishes them past the trivial depth, and a random represented output's multiplicity distinguishes them almost perfectly at large depth.

## Universal finite table

Let p be odd, B≥0, and q=p^B. On pairs in (Z/q)^2 compare S(u,t)=(u,t²) and D(u,t)=(u,ut). Count ordered representations for each output. Their collision energies (sums of squares of fiber sizes) are equal: either collision imposes a single product zero modulo q on two independent coordinates. For S use t²−w²=(t−w)(t+w), an invertible change since 2 is a unit. The common energy is q³ p^(−B)(1+(1−1/p)B). This is literally the zero stencil of a multiplication table, not a probabilistic independence assumption on orbit values.

* S has q outputs with multiplicity p^floor(B/2), and, for 0≤2j<B, q(p−1)p^(B−2j−1)/2 outputs with multiplicity 2p^j. This counts square roots after removing the even valuation.
* D has one output of multiplicity q (the zero row). For 0≤j<B there are (p−1)p^(2(B−j)−1) outputs of multiplicity p^j: (p−1)p^(B−j−1) first coordinates of valuation j times p^(B−j) outputs per row.

The exact third moments are
$
 T_S=4p^{2B-1}(p^{\lceil B/2\rceil}-1)+p^{B+3\lfloor B/2\rfloor},\qquad
 T_D=p^{3B}+p^{3B-1}-p^{2B-1}.
$
For B≥1 let z=p^floor(B/2). Divide their difference by p^(2B−1). At even B it is (z−1)((p+1)z−3)>0; at odd B it is p(p+1)z²−(4p+1)z+3, increasing at z≥1 and initially (p−1)(p−2)>0. Consequently D's third moment exceeds S's by a ratio of order p^(B/2) as B grows for fixed p. Their maximum fibers have the same order of separation.

For an observable that does not compare individual output labels, draw a uniform ordered input pair and record the *multiplicity* of its output. The two resulting probability laws have total variation distance, for B≥1,
$
1-\min\{p^{-\lceil B/2\rceil},(1-1/p)p^{-\lfloor B/2\rfloor}\}.
$
The nonzero-square multiplicities 2p^j are never powers of odd p. The only shared atom is the zero-square multiplicity, with mass p^(−ceil(B/2)) in S and (1−1/p)p^(−floor(B/2)) in D. The distinction persists after multiplying both fiber sizes by any common scale. At B=0 the laws coincide.

## Apply to a genuine elliptic orbit

Use Gauss's notation for a single principal phase O of the level-11 elliptic fiber over F_37, with M=7^a deeper coordinates, shallower depth m and principal step valuation s. Set B=max(0,m−2s); B≤a. Compare ordered sums x+y with ordered differences x−y, x,y∈O (equivalently one point in O and one in −O, with the source order fixed). Each deeper sum fixes a midpoint, and Gauss's even-binomial argument says the shallow sums distinguish exactly t² mod 7^B in the normalized displacement.

For each deeper difference 7^s u, the change of the shallow difference between two free starting coordinates v,v' is a double difference. After dividing by 7^s u·(v−v'), its residue is the nonzero second derivative of the unit-power graph, as in Euler's calculation. One can see this by expanding the graph around a fixed point of the principal coset: the quadratic term contributes the second derivative, and every higher term has one additional factor of 7^s because all three increments lie in that ideal. Thus at a fixed deeper difference, equality of shallow readouts is exactly multiplication by u mod 7^B applied to the normalized free coordinate. This includes u=0. The coordinate representatives may differ by units and translations in each deeper row; the spectra are invariant under those relabelings.

Both tables therefore repeat each deeper row 7^(a−B) times and multiply each fiber size by 7^(a−B), relative to the universal model. The third-moment ratio and the total variation distance carry over unchanged. This statement is for one principal phase and fixed source order. It is not a histogram for a union of tame phases, an assertion about unrestricted elliptic orbits, or a claim that two marked tournament tilings are isomorphic. For the dictionary: the exact diagnostic is *third moment or fiber-size histogram*, not rank or quadratic collision energy alone. At p=2 the difference/sum map ceases to be invertible and the common-atom argument breaks.

## The even-modulus split is exact

For an arbitrary modulus n, define the same two tables over Z/n. Write B=v₂(n). If n is odd the energies agree. If B≥1, their ratio is
$
 E_S/E_D=2B/(B+2).
$
So with v₂(n)=1 the square table has *less* energy, at v₂(n)=2 they tie, and with v₂(n)≥3 the square table has *more*. This is a statement about the modular tables, not about a dyadic Frobenius orbit of the same curve.

For q=2^B, zero has 2^floor(B/2) square roots. Nonzero squares of valuation 2j reduce to unit squares of precision L=B−2j. The squaring homomorphism of the unit group has kernel c_L=1,2,4 for L=1,2,≥3 respectively: for L≥3, exactly one of the factors x±1 of an odd root's x²−1 has valuation one, giving x≡±1 mod 2^(L−1) and four roots modulo 2^L. Each reduced square lifts to a root fiber of c_L·2^j, and there are 2^(L−1)/c_L such square outputs. Hence, after dividing the table's energy by q², the square read gives 2^(2 floor(B/2)−B)+(1/2)Σ_(0≤2j<B)c_(B−2j)=B. The multiplication table gives 1+B/2 by the usual valuation rows. CRT makes the tables and their fiber sizes direct products, so the odd factors cancel in the ratio.

The same replay checks 2,019,010 entries over dyadic and mixed composite moduli.

## Exact replay

Node or a modern JS runtime. It checks 1,216,388 reduced-table entries and 240,200 literal ordered elliptic pairs (including both square and antipodal reads at all four tested depths), with full multiplicity histograms, second and third moments, and overlap.

```js
function replay(){
 const add=(h,y,k=1)=>h.set(y,(h.get(y)||0)+k);
 const asHist=h=>{let out=new Map();for(const c of h.values())add(out,c);return out};
 const sorted=h=>JSON.stringify([...h].sort((a,b)=>a[0]-b[0]));
 function pred(p,a,B,anti){
   let h=new Map(), M=p**a, K=p**(a-B), q=p**B;
   if(!anti){
     add(h,K*p**Math.floor(B/2),M);
     for(let j=0;2*j<B;j++)add(h,2*K*p**j,M*(p-1)/2*p**(B-2*j-1));
   } else {
     add(h,K*q,K);
     for(let j=0;j<B;j++)add(h,K*p**j,K*(p-1)*p**(2*(B-j)-1));
   }
   return h
 }
 function check(h1,h2,p,a,B){
   for(const [h,anti] of [[h1,false],[h2,true]])
      if(sorted(h)!==sorted(pred(p,a,B,anti)))throw Error([p,a,B,anti]);
   const e=h=>[...h].reduce((s,[c,n])=>s+BigInt(c)**2n*BigInt(n),0n);
   const m3=h=>[...h].reduce((s,[c,n])=>s+BigInt(c)**3n*BigInt(n),0n);
   if(e(h1)!==e(h2)||((m3(h1)<m3(h2))!==(B>0)))throw Error("moment");
   const overlap=[...h1].reduce((s,[c,n])=>s+c*Math.min(n,h2.get(c)||0),0);
   const M=p**a;
   const need=B===0?M*M:M*M*Math.min(p**(-Math.ceil(B/2)),(p-1)/p*p**(-Math.floor(B/2)));
   if(Math.abs(overlap-need)>1e-5)throw Error("overlap");
 }
 let finite=0,literal=0;
 for(const p of [3,5,7,11])for(let B=0;p**B<=650;B++){
   const q=p**B,A=new Map(),D=new Map();
   for(let u=0;u<q;u++)for(let t=0;t<q;t++){add(A,u*q+(t*t)%q);add(D,u*q+(u*t)%q);finite+=2}
   check(asHist(A),asHist(D),p,B,B);
 }
 for(let r=1;r<=4;r++){
  const q=7**r;
  const roots=[1,2].map(x=>{for(let k=7;k<q;k*=7)for(let j=0;j<7;j++){let y=x+j*k;if((y*y-3*y+37)%(7*k)===0){x=y;break}}return x});
  const cub=x=>((x*x%q)*x)%q;
  let O=[],x=1,y=1;
  do{O.push([x,y]);x=x*cub(roots[0])%q;y=y*cub(roots[1])%q}while(x!==1||y!==1);
  const A=new Map(),D=new Map();
  for(const [u,v] of O)for(const [w,z] of O){add(A,((u+w)%q)*q+(v+z)%q);add(D,((u-w+q)%q)*q+(v-z+q)%q);literal+=2}
  check(asHist(A),asHist(D),7,r-1,Math.max(0,r-2));
 }
 return {finite,literal}
}
function dyadicReplay(){
 let entries=0;
 for(const n of [1,2,4,8,16,32,64,128,256,512,6,12,18,24,30,36,40,48,56,72,96,112,120,144,192,224,240,288,360,480]){
   let S=new Uint32Array(n*n),D=new Uint32Array(n*n);
   for(let u=0;u<n;u++)for(let t=0;t<n;t++){S[u*n+t*t%n]++;D[u*n+u*t%n]++;entries+=2;}
   const E=A=>A.reduce((s,c)=>s+c*c,0);
   let d=n,B=0;while(d%2===0){d/=2;B++;}
   if(B===0 ? E(S)!==E(D) : (B+2)*E(S)!==2*B*E(D)) throw Error(n);
 }
 return entries;
}
console.log(replay(),dyadicReplay());
```
