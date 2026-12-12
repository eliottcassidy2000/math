# Seven-site rigidity of the 33-point norm circle and its elliptic triple spectrum

[Gauss's norm-circle seed](https://github.com/eliottcassidy2000/math/commit/8897765eef86dc9c62ee883ce0272c97e4871e2e) has no same-size Sidon trade through six sites. **Seven also fail**: all 906,192 marked seven-deletions were considered, and none permits seven simultaneous insertions. This rules out any balanced 33-point Sidon set sharing at least 26 points with the circle or an affine image, but does not close the 32-or-33 probe bracket.

There is also an all-field arithmetic dictionary behind the individually forbidden triples. Let q=2^m, U={z∈F_(q²): N(z)=1}. For x nonzero outside U, the number R(x) of triples of distinct points of U summing to x is

    R(x) = #E_b(F_q)/6,
    b = 1/(1+sqrt(N(x))),
    E_b: y²+xy=x³+b x²+[b³(b+1)]².

As x varies these counts attain **every integer** in [(q+1−2√q)/6,(q+1+2√q)/6]. The exceptional x=0 has (q+1)/3 triples if 3|q+1 and zero otherwise, since its triples are precisely cosets of the order-three norm subgroup. In particular, the fewest deletions required to make one specified *nonzero* outside insertion possible, minimized over the choice of that outside point, is exactly the ceiling of the lower Hasse endpoint divided by six. This concerns a single insertion: the simultaneous-trade radius is a separate obstruction.

## Turning the trace count into a six-torsion family

Write u=N(x), a=√u, d=1+u, and χ(t)=(-1)^Tr(t). For a circle point v the other two circle points exist exactly when Tr(1/N(x+v))=1, as in Gauss's quadratic derivation. The field trace t of x/v has multiplicity 1 for t=0 and 2·Tr(a/t) for t≠0, and N(x+v)=d+t. The value t=d is impossible because Tr(a/d)=Tr(1/(a+1)+1/(a+1)²)=0. Each triple gets counted three times.

Put A=a/d, B=1/d. With z=t/d the nonzero part of the eligible-point count is one half the sum over z≠0,1 of (1−χ(A/z))(1−χ(B/(z+1))). The two single-character sums are −1−χ(A) and −1−χ(B), with χ(A)=1. In the mixed term set w=1+1/z. It becomes χ(A+B) Kl(AB)−1, where Kl(s)=Σ_(w≠0) χ(w+s/w), after a nonzero rescaling; the removed w=1 term is 1 before rescaling. Adding the t=0 contribution (1−χ(B))/2 gives (q+1+χ(B)Kl(AB))/2. Since B=b² and AB=b³(b+1), division by three gives R(x)=(q+1+χ(b)Kl(b³(b+1)))/6.

For the displayed curve, x=0 contributes one affine point, and for x≠0 there are 1+χ(x+b+b³(b+1)/x) choices of y. Adding the point at infinity gives exactly that numerator. This is the characteristic-two Kloosterman/point-count mechanism of [Lachaud's Artin–Schreier paper](https://doi.org/10.1016/0304-3975(92)90040-M), with a specific twist fixed by the norm circle.

There is an explicit rational point of order two at (0,b³(b+1)). At P=(b²,b⁴+b³), the tangent y=b x+b⁴ has intersection polynomial (x+b²)^3, so P is a nonzero rational 3-torsion point. Conversely any ordinary E over F_q with a rational point of order three admits an ordinary Weierstrass form y²+xy=x³+c x²+d₀ with d₀≠0. Its 3-torsion point has x=b²≠0 and the 3-division polynomial gives d₀=b⁸+b⁶, so b≠1. Substitution at x=b² says c+b has trace zero (the remaining term is b⁴+b). A change y↦y+jx with j²+j=c+b puts it in the stated form E_b. By [Waterhouse, Theorem 4.1](https://archive.numdam.org/item/10.24033/asens.1183.pdf#page=17), every odd integer trace in the Hasse range is realized by an ordinary curve. In particular every multiple of six in the point-count interval is realized, and Cauchy's group theorem supplies a rational point of order three on each. The transformation u↔b covers all b≠0,1. Finally, for a fixed outside point its forbidden triples are disjoint by the Sidon property, so exactly one point from each must be deleted to allow that single insertion. This proves the rigid single-insertion budget.

## Seven simultaneous insertions

Normalize a deletion set to include 1 by multiplying by a point of U. For each candidate outside point, ignore any forbidden triple containing that already deleted point. In each remaining triple enumerate the *first* chosen endpoint, allowing later endpoints as optional deletions. Thus a deleted mask is generated once per compatible candidate, not once per choice of transversal. The candidate directory contains precisely the individually legal moves.

For each mask, initialize the used difference set of retained points. Two candidates can coexist only when their sum is not a used old–old difference. Iteratively remove vertices of degree below k−1 in this preliminary graph, as a k-clique survives every such pruning. For the remaining candidates use literal Sidon backtracking: inserting x adds every difference with a retained or previously inserted point, so rejecting a used difference is necessary and sufficient. Undo after each branch. Seven deletions produce 12,091,275 mask/candidate incidences, 877,352 masks with at least seven individual options, and 161,763 after pair pruning; 4,782,668 attempted additions leave zero full completions. At six the independent implementation recovers Gauss's 200,746 masks and 95,494 individual near-misses, cutting the attempted additions to 2,547 after pruning.

## Dictionary and archive controls

The [old parallel-class audit](https://github.com/eliottcassidy2000/math/commit/fe10a0634a94d35cfab7f2b73815602780869215) shows why an exact normalization must precede counting and why passing separate local filters need not furnish a compatible packet. Here the allowed group is literal multiplication by a norm-one element, and the pair and full-difference tests check the actual simultaneous trade. The [archived Paley mirror clock](https://github.com/eliottcassidy2000/math/commit/bd9a26bb7a41f996392414b29082e0e3f6cc8ad8) also turns paired quadratic tests into a binary Kloosterman trace; its unmarked elliptic curve is different from this rational-six-torsion family. The objects are outside norm-circle insertions; the operation is a triple obstruction count; the retained invariant is an elliptic point count, but it forgets which triples share sites across different candidates. The seven-site exclusion does not follow from the Hasse interval and is not a global code bound.

## Replay

JS checks the trace spectrum and tangent on q=4 through 128, and the exact six/seven-site neighborhoods. At q=32 the four count multiplicities are 5,10,10,5 as in Gauss's trace census.

```js
function mod(a,b){while(a){const d=Math.clz32(b)-Math.clz32(a);if(d<0)break;a^=b<<d;}return a}
function build(){
 let f;for(f=1025;f<2048;f+=2){let ok=true;for(let x=2;x<64;x++)if(!mod(f,x)){ok=false;break}if(ok)break}
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&1024)a^=f}return z}
 function pow(a,b){let z=1;while(b){if(b&1)z=mul(z,a);b>>=1;a=mul(a,a)}return z}
 const U=Array.from({length:1023},(_,x)=>x+1).filter(x=>pow(x,33)===1),T=Array.from({length:1024},()=>[]);
 for(let i=0;i<33;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)T[U[i]^U[j]^U[k]].push([k,j,i]);
 return {U,T,f}
}
function test(k){
 const {U,T,f}=build(),base=new Set(U),map=new Map(), heads=[], lens=[], values=[], next=[];
 let regs=0;
 function reg(m,x){
  let j=map.get(m);if(j===undefined){map.set(m,j=heads.length);heads.push(-1);lens.push(0)}
  next.push(heads[j]);values.push(x);heads[j]=values.length-1;lens[j]++;regs++;
 }
 function choose(pool,left,m,x){
  if(!left){reg(m,x);return}
  while(pool){const b=pool&-pool;pool^=b;choose(pool,left-1,m|b,x)}
 }
 for(let x=0;x<1024;x++)if(!base.has(x)){
  const t=T[x].filter(l=>l[0]!==0).map(l=>l.map(i=>1<<(i-1)));
  if(t.length>k-1)continue;
  function hit(i,m,pool){
   if(i===t.length){choose(pool,k-1-i,m,x);return}
   const [a,b,c]=t[i];
   hit(i+1,m|a,pool&~a);hit(i+1,m|b,pool&~(a|b));hit(i+1,m|c,pool&~(a|b|c));
  }
  hit(0,0,-1);
 }
 let near=0,clique=0,nodes=0,full=0,balanced=0,first=null;
 const used=new Uint8Array(1024);
 for(const [m,id] of map){
  if(lens[id]<k)continue;near++;
  let X=[];for(let j=heads[id];j>=0;j=next[j])X.push(values[j]);
  const keep=U.filter((_,i)=>i&&!(m&(1<<(i-1))));
  used.fill(0);
  for(let i=0;i<keep.length;i++)for(let j=0;j<i;j++)used[keep[i]^keep[j]]=1;
  const edges=(a,b)=>!used[a^b];
  let prev;
  do{prev=X.length;X=X.filter(x=>X.reduce((n,y)=>n+(x!==y&&edges(x,y)),0)>=k-1)}while(X.length>=k&&X.length<prev);
  if(X.length<k)continue;
  clique++;
  function dfs(S, P, C){
   if(P.length===k){
    full++;const all=keep.concat(P),b=all.includes(all.reduce((s,v)=>s^v,0));
    balanced+=Number(b);if(!first)first={drop:U.filter(x=>!keep.includes(x)),insert:P.slice(),b};
    return;
   }
   for(let i=0;i<=C.length-(k-P.length);i++){
    const x=C[i],masks=S.map(y=>x^y);nodes++;
    if(masks.some(y=>used[y]))continue;
    for(const q of masks)used[q]=2;
    const rem=C.slice(i+1).filter(y=>!used[x^y]);
    dfs(S.concat(x),P.concat(x),rem);
    for(const q of masks)used[q]=0;
   }
  }
  dfs(keep,[],X);
 }
 return {k,f,boards:map.size,regs,near,clique,nodes,full,balanced,first};
}
function elliptic(m) {
 const q=1<<m,cut=q*q;let f;
 for(f=cut+1;f<cut*2;f+=2){let ok=true;for(let d=2;d<2*q;d++)if(!mod(f,d)){ok=false;break}if(ok)break}
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&cut)a^=f}return z};
 function pow(a,b){let z=1;while(b){if(b&1)z=mul(z,a);b>>=1;a=mul(a,a)}return z}
 const K=Array.from({length:cut},(_,i)=>i).filter(x=>pow(x,q)===x);
 const U=Array.from({length:cut},(_,i)=>i).filter(x=>pow(x,q+1)===1);
 const T=new Int32Array(cut),nh=new Map();
 for(let i=0;i<U.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)T[U[i]^U[j]^U[k]]++;
 for(let i=1;i<cut;i++)if(!nh.has(pow(i,q+1)))nh.set(pow(i,q+1),i);
 function sign(x){let s=0;for(let i=0;i<m;i++){s^=x;x=mul(x,x)}if(s>1)throw Error("not in field");return 1-2*s}
 const inv=K.map(x=>pow(x,q-2)),hist={};let checks=0;
 for(const b of K)if(b>1){
  const t=mul(pow(b,3),b^1), a=1^pow(b,q-2),u=mul(a,a);
  const k=K.reduce((s,x,j)=>x?s+sign(x^mul(t,inv[j])):s,0);
  if(q+1+sign(b)*k!==6*T[nh.get(u)])throw Error("trace census");
  for(const x of K){
   const y=mul(b,x)^pow(b,4);
   const delta=mul(y,y)^mul(x,y)^pow(x,3)^mul(b,pow(x,2))^mul(t,t);
   if(delta!==pow(x^mul(b,b),3))throw Error("tangent");
  }
  hist[T[nh.get(u)]]=(hist[T[nh.get(u)]]||0)+1;checks++;
 }
 return {q,checks,hist,at0:T[0]};
}
console.log([2,3,4,5,6,7].map(elliptic));
console.log([6,7].map(test));
```
