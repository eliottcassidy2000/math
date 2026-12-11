# Odd shared clocks inside even Frobenius: a tiered elliptic cover law

[Kaczynski's elliptic hypergraph covers](https://github.com/eliottcassidy2000/math/blob/2d009221c70a07885111cc90bafa5a286292f05d/05-knowledge/results/kaczynski_elliptic_moving_palette_hypergraph_covers_20261211.md) use odd-order Frobenius, and the [mixed antipodal staircase](gauss_mixed_dyadic_frobenius_palette_staircase_20261211.md) uses pure powers of two. They combine on actual supersingular curves. A binary bank can pay an odd clock once at its maximum dyadic width. An abstract palette must buy odd clocks separately in every dyadic tier, even when the same prime hits all tiers.

## Exact costs

For each torsion prime \(\ell_i\), suppose \(D=2\bmod\ell_i\) has odd order \(L_i>1\) and \(2^{a_i}\mid\ell_i-1\). Choose \(h_i\) of exact order \(2^{a_i}\). Choose \(p\equiv3\bmod4\) and \(-p\equiv2h_i\bmod\ell_i\) by CRT and Dirichlet; use the supersingular curve \(y^2=x^3-x\) over \(\mathbb F_{p^2}\), on which Frobenius is \([-p]\). The same construction works with any integer scalar D whose specified residues have those orders, instead of doubling. In particular for arbitrary nonempty finite hyperedges on odd prime labels, take \(L_i\) to be the product of its labels, choose distinct \(\ell_i\equiv1\bmod 2^{a_i}L_i\), and choose one integer D with order \(L_i\) in each residue field by CRT. For actual doubling the stated order condition is needed and the example below meets it.

Work after an extension degree e coprime to all \(L_i\), so all odd blind conditions remain. Set \(b_i=\max(a_i-v_2(e),0)\), \(M=2^{\max b_i}\). Let H be the minimum sum of odd primes in a set meeting every prime-divisor set of \(L_i\). Let H_b denote the same minimum using only indices i in tier \(b_i=b\) (zero for an empty tier). Then the minima at all positive prime-power depths are
\[
       \text{moving binary charts}= M H,\qquad
       \text{abstract palette states}=2H_0+\sum_{b\ge1}2^b H_b.
\]
For a fully invariant binary pair the least allowed extension is \(2^{\max a_i}\) times the minimum *product* of odd prime labels hitting every clause. This last degree allows odd factors in e; the chart and palette formulas above concern the regime in which no odd clause has yet been hit by the extension.

## Proof

It suffices to test the pure prime modules, not all mixed directions: select the first nonzero primary component of a direction and multiply it down to exact prime torsion. This map commutes with the scalar Frobenius, D, and negation, and the pure modules are themselves included. This is the [equivariant component selector](https://github.com/eliottcassidy2000/math/blob/aff9f15ce521795bf3a139286a542020d8c95dae/05-knowledge/results/kaczynski_heterogeneous_antipodal_elliptic_clock_staircase_20261211.md), now with an independent odd clause in each chosen sector.

In a pure prime sector the Frobenius period is \(N=2^b L_i\). Doubling is its s-th power, where \(s\equiv0\bmod 2^b\) and s is a unit modulo \(L_i\). Every chart coordinate cycle must be divisible by M when M>1, since the pure top-tier direction has negation as its halfway return. In a cycle of length m divisible by M, the sign word over the direction can have period \(d=\gcd(m,N)\). At positive b choose a word of exact period d whose half-shift complements it; at tier zero choose any exact-period word and define its negative on the distinct negative orbit. Thus the word distinguishes D exactly when some odd prime dividing \(m\) also divides \(L_i\). If one coordinate cycle has several distinct odd primes, split them into cycles of length \(M r\) for each odd prime r: the sum does not increase because the product of distinct odd primes is at least their sum, and the same clauses remain covered. Prime powers beyond the first make no difference. The binary optimum is therefore \(MH\).

For the abstract palette, at b>0 a state period must divide \(2^b L_i\) and have exact 2-part \(2^b\) to implement negation. To detect D it must include an odd prime from \(L_i\). One cycle of length \(2^b r\) with half-turn reversal suffices for label r. If an available period contains several odd primes, replacing its odd part by any one of them still serves every clause the original cycle served, and costs no more. At tier zero the state period is odd; two distinct cycles are required, exchanged by reversal. No cycle can serve two different tiers. This proves the additive tier formula.

For an invariant pair, first kill every dyadic tier: otherwise a pure positive tier contains negation in the Frobenius orbit and bars invariant signs. Once all tiers vanish, D is still in the extended Frobenius orbit of a pure sector precisely if the extension is coprime to \(L_i\). Hitting every clause is necessary, and sufficient by the prime selector and the two-bit closing test.

## A concrete doubling example

Take \(\ell_1=73,\ell_2=337\); their doubling orders are 9 and 21. The respective \(h_i=46,111\) have orders 4 and 8; the prime \(p=151091\) has the prescribed residues. The curve has 151092 points over \(\mathbb F_p\). The odd prime 3 hits both clauses, but the two initial dyadic tiers are different.

| Extension degree | Binary charts | Abstract states |
|---:|---:|---:|
|1|24|36|
|2|12|18|
|4|6|12|
|8|3|6|

The minimum degree for a fixed pair is 24: its dyadic part must pay 8 and its odd part can pay 3. The costs hold at all 73- and 337-power depths. The replay explicitly checks the field trace, scalar orders and both optimal cyclic actions on all 24,600 nonzero scalar directions at each displayed extension (98,400 direction checks); the equivariant coordinate selector extends that check to rank two. These are finite Frobenius transport results, not an absolute shtuka.

~~~js
const p=151091,P=[73,337],n=P[0]*P[1],mod=(x,y)=>(x%y+y)%y;
for(let i=2;i*i<=p;i++)if(p%i===0)throw Error("prime");
const sq=new Uint8Array(p);for(let y=1;y<p;y++)sq[y*y%p]=1;
let count=1;for(let x=0;x<p;x++){let t=mod(x*x*x-x,p);count+=t===0?1:2*sq[t]}
if(count!==p+1)throw Error("trace");
function pow(a,b,m){let y=1;for(;b;b>>=1,a=a*a%m)if(b&1)y=y*a%m;return y}
function ord(a,m){let x=a,e=1;while(x!==1){x=x*a%m;e++}return e}
if(ord(2,73)!==9||ord(2,337)!==21||ord(mod(-p,73),73)!==36||ord(mod(-p,337),337)!==168)throw Error("orders");
let checks=0,out=[];
for(let j=0;j<=3;j++){
 const deg=2**j,as=[Math.max(0,2-j),Math.max(0,3-j)],bits=3*2**Math.max(...as),mask=(1<<bits)-1,T=[],R=[],start={};
 function cycle(b){let m=3*2**b,s=T.length;start[b]=s;
  for(let k=0;k<m*(b===0?2:1);k++){
   T.push(s+m*Math.floor(k/m)+(k+1)%m);
   R.push(b?s+(k+m/2)%m:s+(k<m?k+m:k-m));
  }
 }
 [...new Set(as)].forEach(cycle);
 const rot=x=>((x<<1)&mask)|(x>>(bits-1));
 let local=P.map((l,i)=>{
  let b=as[i],m=3*2**b,g=pow(mod(-p,l),deg,l),cert=new Int32Array(l).fill(-1),pal=new Int16Array(l).fill(-1),st=0;
  for(let k=0;k<bits;k++)if(b?k%m<m/2:k%m===0)st|=1<<k;
  for(let x=1;x<l;x++)if(cert[x]<0){
   let z=x,c=st,a=start[b];do{cert[z]=c;pal[z]=a;cert[l-z]=c^mask;pal[l-z]=R[a];z=z*g%l;c=rot(c);a=T[a]}while(z!==x)
  }
  return {cert,pal}
 });
 function state(x){let i=x%P[0]?0:1;return [local[i].cert[x%P[i]],local[i].pal[x%P[i]]]}
 for(let x=1;x<n;x++){
  let [a,b]=state(x),[c,d]=state(2*x%n),[e,f]=state(n-x),[g,h]=state(x*pow(mod(-p,n),deg,n)%n);
  if(a===c||b===d||e!==(a^mask)||f!==R[b]||g!==rot(a)||h!==T[b])throw Error("transport");
  checks++;
 }
 out.push({deg,bits,palette:T.length});
}
console.log({p,count,checks,out});
~~~
