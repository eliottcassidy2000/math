# Rank-free cap 70 at depth six on the same witness chain

The [rank-free cap-71 certificate at depth five](https://github.com/eliottcassidy2000/math/blob/88d9a1cf81bc76e729e9cf7a0d8e62f312ec481a/research/cauchy-gilbreath-rank-free-sharp-cap71-depth-five.md) extends to **sharp cap 70 at depth six**, retaining exactly its same 122,188-jump unindexed prime chain and earlier arithmetic checks. The extension needs ten extra proper-divisor checks and one extra prime witness. It does not use an indexed parity tape or read exact gap values. Combined totals are 49 divisors and five additional prime witnesses beyond the chain.

## The four words that would otherwise need a denser chain

A forbidden depth-six apex is 71 by the depth-five cap. Follow a parent of height at least 71 back to depth three; the inherited caps make ordinary outward extension a complete pullback enumeration. Starting at depth three the counts are 356, 1,140, 2,680 and 7,048, respectively. Only four resulting seven-letter words lack a half-gap at least 74:
```
72 72 72 72 1 72 72
72 72 72 72 72 72 1
1 72 72 72 72 72 72
72 72 1 72 72 72 72
```
The partial sums of doubled half-gaps of each word occupy all five residues modulo 5; none can start after prime 5. Thus the same seven long transitions of the existing witness chain suffice for placement. This illustrates a qualitative role of the wheel: not only pruning placed candidates, but removing exactly the templates that would require a denser chain.

After placement and screening mod 3 and mod 5, there are 29,525 candidate prime words. The earlier divisors kill 11,452; the chain plus the earlier four verified primes kill another 18,041. The following additional checks kill all remaining 32. Zero means to verify primality and use the prime strictly inside one proposed gap.
```
4652503 691
13626421 739
11114083 23
8421413 7
15203969 11
7230487 11
4652539 983
4652579 0
4652543 7
11114131 7
4652573 31
```
The cap is attained by extending the previous witness at 4,652,353 with the next prime 4,652,579: the raw half-gaps (77,3,4,6,9,8,6) have depth-six apex 70. The only genuine starting primes not allowed by screening both residues are 3 and 5; verify both initial cones literally. Later rows through depth nine inherit cap 70 by monotonicity, and the same witness extended through 4,652,617 attains it there too. No claim is made about a reset.

## Replay

```js
const N=16290089,bad=new Uint8Array(N+1);
for(let p=3;p*p<=N;p+=2)if(!bad[p])for(let q=p*p;q<=N;q+=2*p)bad[q]=1;
const prime=p=>p===2||(p>=3&&p%2===1&&!bad[p]);
const marks=[[2010733,2010881],[4652353,4652507],[7230331,7230479],[8421251,8421403],[11113933,11114087],[13626257,13626407],[15203977,15204131]];
const past=[[4652347,7],[11113927,11],[15204137,13],[8421247,59],[15203971,19],[8421409,17],[4652515,5],[11114095,5],[13626409,2003],[15204139,103],[4652345,5],[11113925,5],[4652509,17],[11114089,7],[8421245,5],[8421419,0],[13626247,53],[4652531,13],[11114111,1559],[2010883,7],[7230329,223],[8421427,7],[7230485,5],[2010731,317],[4652527,11],[11114107,17],[11114123,0],[4652351,11],[11113931,29],[13626419,23],[4652549,11],[15203959,89],[15203975,5],[15204133,7],[4652519,349],[11114099,191],[8421401,401],[11114129,13],[4652551,0],[11114137,47],[4652561,881],[4652567,0],[13626233,1543]];
const extra=[[4652503,691],[13626421,739],[11114083,23],[8421413,7],[15203969,11],[7230487,11],[4652539,983],[4652579,0],[4652543,7],[11114131,7],[4652573,31]];
const C=[77,74,73,72,72,71,71], chain=new Set([3]);let pos=3;
for(const [u,v] of [...marks,[N,N]]){
 if(!prime(u)||!prime(v))throw Error("anchor");
 while(pos<u){let z=Math.min(u,pos+146);while(!prime(z))z--;
  if(z<=pos)throw Error("chain");pos=z;chain.add(z);}
 pos=v;chain.add(v);
}
if(chain.size!==122189)throw Error("chain count");
const comp=new Set,more=new Set,morePrime=new Set;
for(const [set,list] of [[comp,past],[more,extra]])for(const [x,d] of list){
 if(!d){if(!prime(x))throw Error("prime check");(set===comp?chain:morePrime).add(x);}
 else{if(x%d||d<=1||d>=x)throw Error("divisor");set.add(x);}
}
function f(w,lim){
 const a=w.slice();
 for(let r=1;r<w.length;r++)for(let i=0;i<w.length-r;i++){
  a[i]=Math.abs(a[i]-a[i+1]);
  if(r<=lim&&a[i]>C[r])return -1;
 }
 return a[0];
}
const wheel=w=>[1,2].some(s=>w.every(h=>(s=(s+2*h)%3)!==0));
let W=[], w=[];
for(let k=0;k<4;k++){
 function rec(){
  const i=w.length;
  if(i===4){if(f(w,3)>=71&&wheel(w))W.push(w.slice());return;}
  for(let x=i===k?72:1;x<=(i<k?71:77);x++){w.push(x);rec();w.pop();}
 }
 rec();
}
const ct=[W.length];
for(let r=4;r<=6;r++){
 const next=new Map;
 for(const w of W)for(let x=1;x<=77;x++)for(const u of [[x,...w],[...w,x]])
  if(f(u,r)>=71&&wheel(u))next.set(u.join(),u);
 W=[...next.values()];ct.push(W.length);
}
if(String(ct)!=="356,1140,2680,7048")throw Error("bad pullback");
const seen=new Map;let small=0;
for(const w of W){
 if(Math.max(...w)<74){
  small++;
  const r=new Set([0]);let t=0;for(let x of w){t=(t+2*x)%5;r.add(t);}
  if(r.size!==5)throw Error("unmarked word");continue;
 }
 for(let k=0;k<w.length;k++)if(w[k]>=74)
 for(const [u,v] of marks)for(let t=u;t+2*w[k]<=v;t+=2){
  const q=[t-2*w.slice(0,k).reduce((a,b)=>a+b,0)];
  for(let h of w)q.push(q.at(-1)+2*h);
  if(q[0]>5&&q.at(-1)<=N&&q.every(x=>x%3&&x%5))seen.set(q.join(),q);
 }
}
function inside(q,set){
 return q.slice(0,-1).some((a,i)=>{
  for(let x=a+2;x<q[i+1];x+=2)if(set.has(x))return true;
  return false;
 });
}
let div=0,skips=0,last=0;
for(const q of seen.values()){
 if(q.some(x=>comp.has(x))){div++;continue;}
 if(inside(q,chain)){skips++;continue;}
 last++;
 if(!q.some(x=>more.has(x))&&!inside(q,morePrime))throw Error("uncovered candidate "+q);
}
if(small!==4||seen.size!==29525||div!==11452||skips!==18041||last!==32)throw Error("coverage");
for(const [p,sharp] of [
 [[3,5,7,11,13,17,19,23],false],[[5,7,11,13,17,19,23,29],false],
 [[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579,4652581,4652603,4652617],true]]){
 for(let i=0;i<p.length;i++){
  if(!prime(p[i]))throw Error("local prime");
  if(i)for(let x=p[i-1]+1;x<p[i];x++)if(prime(x))throw Error("local gap");
 }
 const x=p.slice(1).map((q,i)=>(q-p[i])/2);
 if(!sharp&&f(x,0)>70)throw Error("head");
 if(sharp&&[6,7,8,9].some(r=>f(x.slice(0,r+1),0)!==70))throw Error("sharpness");
}
```

Archive directions: [two-gap wheel obstructions](./littlewood-gilbreath-exact-two-gap-wheel-all-caps.md) exclude a whole symbolic pattern by residue coverage rather than measuring it; [graded outside caps](./gilbreath-exception-patches-graded-outside-caps.md) keep the ordinary and exceptional locations separate; [word-lane finite factorizations](./gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) keep a marked consequence without storing all unrelated completions. None of these rank-free finite bounds supplies a uniform cap on actual prime gaps.
