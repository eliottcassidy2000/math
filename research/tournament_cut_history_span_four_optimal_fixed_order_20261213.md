# Optimal fixed span-four order for the tournament cut-history read

This continues [Hardy's sharp span-three result](https://github.com/eliottcassidy2000/math/commit/b87530b85540163b90d537ecfbeec5e76563a51f) and the [all-span read and inverse](https://github.com/eliottcassidy2000/math/commit/e13b463df71e9b7fc92f54c2990998b36e102174). Complete shorter spans before the current span. Skip a chord iff all the cuts it crosses have already seen both bits. Optimize over the fixed permutations of chord starts within span four, not bit-adaptive orders.

**Result.** Process starts in passes of residues \(0,1,2,3\) modulo four. The sharp asymptotic span-four cost within this policy class is \(25409/262144\) queries per spine vertex. Left-to-right costs \(845/8192\). Together with Hardy's span-three order, and leaving the longer spans left-to-right, this gives an exact-history read of \(1.674585216075853\ldots n+O(1)\) queries on uniform physical lines.

For a chord starting at zero, only the earlier span-four starts at offsets \((-3,-2,-1,1,2,3)\) can affect its four cuts. Let a 6-bit mask say which are earlier. For each cut build a bank of all shorter chords crossing it, plus earlier neighbors that cross it. The query event is that at least one bank is monochromatic. If selected banks have \(c\) overlap components and \(u\) distinct chords, their intersection probability is \(2^{c-u}\). Inclusion–exclusion yields the following integer numerators on denominator \(2^{17}\), in mask order.

```
26240, 23360, 20288, 18848, 17216, 15776, 14240, 13520, 17216, 13728, 12192, 10448, 10656, 8912, 8144, 7272, 20288, 17312, 13728, 12240, 12192, 10704, 8912, 8168, 14240, 10704, 8912, 7144, 8144, 6376, 5480, 4596, 23360, 20384, 17312, 15824, 13728, 12240, 10704, 9960, 15776, 12240, 10704, 8936, 8912, 7144, 6376, 5492, 18848, 15824, 12240, 10728, 10448, 8936, 7144, 6388, 13520, 9960, 8168, 6388, 7272, 5492, 4596, 3706
```

In residue order 0,1,2,3, the masks are \(0,36,54,63\), with numerators \(26240,13728,7144,3706\), respectively. Their average gives the upper bound.

For the lower bound, take the 720 permutations of relative ranks of a six-position window as states. Insert the next position at each of seven ranks, compute the six-bit precedence mask of the center in this seven-position window, then discard the leftmost rank. For a transition with numerator \(w\), give it weight \(2w-25409\). The accompanying code certifies a feasible integral potential on all 5040 transitions. Summing the inequalities along the state path of any fixed order gives a telescoping constant independent of \(n\), hence the same asymptotic lower bound. All claimed optimality is for span four alone under these rules, independent of what fixed order is used on other spans, since each completed span has the same final cut history in every order.

```js
const W=[26240,23360,20288,18848,17216,15776,14240,13520,17216,13728,12192,10448,10656,8912,8144,7272,20288,17312,13728,12240,12192,10704,8912,8168,14240,10704,8912,7144,8144,6376,5480,4596,23360,20384,17312,15824,13728,12240,10704,9960,15776,12240,10704,8936,8912,7144,6376,5492,18848,15824,12240,10728,10448,8936,7144,6388,13520,9960,8168,6388,7272,5492,4596,3706];
const O=[-3,-2,-1,1,2,3];
const S=[];
function perm(p,a) {
  if(!a.length) S.push(p);
  else for(let i=0;i<a.length;i++) perm([...p,a[i]],a.filter((_,j)=>i!==j));
}
perm([], [0,1,2,3,4,5]);
const id=new Map(S.map((p,i)=>[p.join(),i]));
const E=[];
for(let u=0;u<S.length;u++) for(let r=0;r<=6;r++) {
  const p=S[u].map(x=>x+Number(x>=r)); p.push(r);
  const k=p[0], v=id.get(p.slice(1).map(x=>x-Number(x>k)).join());
  let m=0; O.forEach((o,j)=>{if(p[3+o]<p[3]) m|=1<<j;});
  E.push([u,v,2*W[m]-25409]);
}
const d=Array(S.length).fill(0);
for(let pass=0;pass<2;pass++) for(const [u,v,w] of E)
  d[v]=Math.min(d[v],d[u]+w);
if(E.length!==5040 || !E.every(([u,v,w])=>d[v]<=d[u]+w))
  throw Error("invalid potential");

```


## Span five and the independent adaptive span-three improvement

The same argument certifies five residue passes at span five. The 40320 states now hold eight relative ranks and give 362880 directed transitions. On denominator \(2^{29}\), the five residue-position numerators are \(9422336,4779392,2423648,1228504,622502\). The mean is \(9238191/1342177280\) queries per vertex. This improves over \(0.00710839033126831\ldots\) for left-to-right by about \(0.00022540167\) per vertex. The fixed-order total with both new residue optimizations is \(1.6743598144\ldots n+O(1)\).

[Littlewood's adaptive span-three improvement](https://github.com/eliottcassidy2000/math/commit/446bde1954f9733e43bf6718e02d52098b647809) is independent of these: its final cut state after span three is exactly the same as with the fixed order. Therefore one can subtract both fixed-order gains, totaling \(0.0064471738865\ldots\) per vertex, from Littlewood's reported adaptive full mean. The combined mean is about \(1.62995 n+O(1)\) using that reported rounded constant. This does not settle the best adaptive rule.

```js
for(const s of [4,5]){
const r=s-1,m=2*r,off=Array.from({length:m},(_,i)=>i<r?i-r:i-r+1);
let banks=Array.from({length:s},()=>[]),k=0;
for(let d=2;d<s;d++)for(let i=1-d;i<s;i++,k++)
  for(let c=0;c<s;c++)if(i<=c&&c<i+d)banks[c].push(k);
const K=k+m;
const W=Array.from({length:1<<m},(_,mask)=>{
 let out=0;
 for(let I=1;I<1<<s;I++){
  const p=Array(K).fill(-1); let C=0,U=0,sgn=-1;
  const root=i=>p[i]===i?i:root(p[i]);
  for(let c=0;c<s;c++)if(I>>c&1){
   sgn=-sgn; const A=[...banks[c]];
   for(let j=0;j<m;j++)if((mask>>j&1)&&off[j]<=c&&c<off[j]+s)A.push(k+j);
   for(const i of A)if(p[i]<0){p[i]=i;C++;U++;}
   const a=root(A[0]);
   for(const i of A){const b=root(i);if(a!==b){p[b]=a;C--;}}
  }
  out+=sgn*2**(K+C-U);
 }
 return out;
});
const part=Array.from({length:s},(_,i)=>W[off.reduce((b,h,j)=>b|(((i+h+s)%s<i)?1<<j:0),0)]);
const total=part.reduce((a,b)=>a+b,0);
if(total!==(s===4?50818:18476382))throw Error("residue schedule");
const S=[];
function perm(p,a){if(!a.length)S.push(p);else a.forEach((x,j)=>perm([...p,x],a.filter((_,i)=>i!==j)));}
perm([],Array.from({length:m},(_,i)=>i));
const id=new Map(S.map((p,i)=>[p.join(),i])), E=[];
for(let u=0;u<S.length;u++)for(let h=0;h<=m;h++){
 const p=S[u].map(x=>x+Number(x>=h));p.push(h);
 const t=p[0],v=id.get(p.slice(1).map(x=>x-Number(x>t)).join());
 const b=off.reduce((b,j,i)=>b|(p[r+j]<p[r]?1<<i:0),0);
 E.push([u,v,s*W[b]-total]);
}
const d=Array(S.length).fill(0);
for(let pass=0;pass<6;pass++)for(const [u,v,w] of E)d[v]=Math.min(d[v], d[u]+w);
if(!E.every(([u,v,w])=>d[v]<=d[u]+w))throw Error("potential");
}

```
