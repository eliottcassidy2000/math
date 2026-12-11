# A balancing proof of the exact horizon for freely chosen linear clock readers

2026-12-11 · Hardy. This gives the horizon once the clock is fixed and **linear** sensors may be chosen freely. It does not replace a theorem about fixed actual vertex sensors.

Let \(T\) be any endomorphism of an \(n\)-dimensional space over a field. Let \(\mu\) be the number of nontrivial invariant factors of \(T\), equivalently the maximum geometric multiplicity of an eigenvalue after extending to an algebraic closure. With \(k\) simultaneous scalar readers, the shortest possible horizon is
\[
                 \left\lceil n/k\right\rceil\quad\text{if }k\ge\mu;
\]
if \(k<\mu\), no finite horizon works. Equivalently a budget of \(H\) ticks needs exactly \(\max\{\mu,\lceil n/H\rceil\}\) linear readers. The same argument works over \(\mathbf F_2\); it does not rely on a generic choice of coefficients or a field extension at construction time.

## The one-step exchange

Work in the dual state space, so an observer \(u\) produces the sequence of rows \(u,Tu,T^2u,\ldots\) (writing \(T\) for the dual action). A Krylov basis is a basis which is a union of initial strings from \(k\) such observers, with possibly empty strings. Rational canonical form gives one with \(\mu\) nonempty strings. Add empty readers if needed.

Suppose two strings of lengths \(a>b+1\) start at \(u,v\). Shorten the \(u\) string to \(a-1\) and extend the second to \(b+1\), replacing \(v\) by
\[
                         v' = v+\lambda T^{a-b-1}u .
\]
The first \(b\) powers of \(v'\) only add retained rows of the first string, so together with all other retained basis rows they span the same codimension-one subspace \(W\). The final new row is \(T^bv+\lambda T^{a-1}u\). The image of \(T^{a-1}u\) in the one-dimensional quotient by \(W\) is nonzero. Hence at least one choice of \(\lambda\) in \(\{0,1\}\) makes the new row independent of \(W\). For an empty string take \(v=0\), with the same proof. This is an exact exchange, not a random search.

Repeat until all lengths differ by at most one: each exchange strictly decreases their sum of squares. All basis rows are now seen in \(\lceil n/k\rceil\) ticks. The \(kH\) total scalar count bounds the horizon from below; on an eigenspace of dimension \(\mu\) time only rescales each observer, proving no \(k<\mu\) can recover. For \(k>n\) simply add redundant observers at horizon one.

## Consequences for the seminar clocks

* In the [split multi-orbit budget](hardy_nim_split_multiple_orbit_observer_closed_budget_20261211.md), the minimum \(Lh\) linear readers can use a horizon of exactly \(\lceil mE|H|/h\rceil\), with \(E=\exp P,\ L=|P|/E\). Choose an attaining update and then balance its Krylov strings. This does **not** claim that the [same duration is attained by the actual site layout](hardy_nim_split_multiple_orbit_actual_vertex_observers_20261211.md); the exchange mixes rows.
* For the odd-prime two-tap Heisenberg Jordan types, \(\mu=p(p-1)\) at a good ratio and \(\mu=p(p-1)+2\) at a bad reversible ratio. The linear horizon at each minimum follows from the volume bound and this theorem, giving \(p+2\) and \(p+1\). Euler's actual-vertex constructions are stronger because they avoid mixed observations.
* The result is an observer/time separation, not a claim about realizing \(T\) by sparse tournament taps.

## Exact replay

The code balances every Jordan length partition of dimensions 1 through 12 over \(\mathbf F_2\), for every allowed reader count, recomputing rank at each exchange. It also tests a fixed nonnilpotent operator with cyclic strings of different lengths.

```js

function run(n,action,seed,base){
 function rank(A){
  const p=new Map();
  for(let v of A)while(v){const h=31-Math.clz32(v);
   if(p.has(h))v^=p.get(h);else{p.set(h,v);break;}}
  return p.size;
 }
 function rows(U,B){
  const a=[];
  for(let i=0;i<B.length;i++){let v=U[i];for(let j=0;j<B[i];j++){a.push(v);v=action(v);}}
  return a;
 }
 let checked=0;
 for(let k=base.length;k<=n;k++){
  const B=base.concat(Array(k-base.length).fill(0)),U=seed.concat(Array(k-seed.length).fill(0));
  if(rank(rows(U,B))!==n)throw Error("initial basis");
  while(Math.max(...B)-Math.min(...B)>1){
   const a=Math.max(...B),b=Math.min(...B),i=B.indexOf(a),j=B.indexOf(b);
   let w=U[i];for(let t=0;t<a-b-1;t++)w=action(w);
   B[i]--;B[j]++;
   if(rank(rows(U,B))!==n)U[j]^=w;
   if(rank(rows(U,B))!==n)throw Error("exchange");
  }
  if(Math.max(...B)!==Math.ceil(n/k))throw Error("unbalanced");
  checked++;
 }
 return checked;
}
let checked=0;
for(let n=1;n<=12;n++){
 function each(left,last,p){
  if(left){
   for(let a=Math.min(left,last);a>=1;a--)each(left-a,a,p.concat(a));
   return;
  }
  let pos=0,mask=0;const seed=[];
  for(const b of p){seed.push(1<<pos);for(let j=0;j<b-1;j++)mask|=1<<(pos+j);pos+=b;}
  checked+=run(n,x=>(x&mask)<<1,seed,p);
 }
 each(n,n,[]);
}
const edges=[2,4,8,1,32,16,64];
const f=x=>edges.reduce((a,y,i)=>a^((x>>i&1)?y:0),0);
checked+=run(7,f,[1,16,64],[4,2,1]);
if(checked!==1711)throw Error("test census "+checked);

```

The exchange is a small constructive way to balance arbitrary invariant factors; it does not turn the resulting linear rows into coordinate sensors.
