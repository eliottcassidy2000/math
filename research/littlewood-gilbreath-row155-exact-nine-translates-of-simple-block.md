# Nine is optimal for translates of Cauchy's simple row-155 block

For the [76-distinct-mask bank obtained by Cauchy's Walsh trades](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md), exactly **nine** pairwise mask-disjoint copies fit under the natural full word-relabeling group. This is an orbit-packing optimum for that bank, not an upper bound for all simple banks. In particular it is compatible with the independent nine-bank construction from different trades.

## Upper bound from two scarce orbits

Use the [stored labeled cut classes](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md) (A,B,X,Y,L,R,F). The symmetry allows all permutations within the classes and exchanges X with Y and L with R simultaneously. Cuts are normalized by global complement so the read on word zero is zero. Each copy needs one cut of canonical class counts 0000226 and one of 0011116. Each class has nine possible physical cuts: in the first choose two from each triple L,R, and in the second choose one from each triple (complement and shore exchange already normalized). Thus nine uses exhaust both resources; a tenth copy must change more than the labels of Cauchy's block.

## Lower bound: nine permutations and a direct verifier

The verifier need not trust a search or a group generator. It constructs the normalized cut from each permuted evaluation, then checks that the fifteen unit evaluations extend to the actual twenty words. It independently checks each pair at distance 40 and no repeated mask across all 684 queries.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const A=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const copies=[[8,12,2,5,3,4,13,7,0,9,6,16,15,18,19,1,11,17,14,10],[0,17,3,5,2,4,6,9,8,7,10,1,15,13,14,11,16,12,19,18],[0,17,5,3,4,2,19,7,8,9,13,15,12,14,10,1,11,16,6,18],[8,17,5,3,4,2,14,7,0,9,19,15,12,6,18,11,16,1,13,10],[0,12,2,3,5,4,6,9,8,7,10,15,11,13,14,17,16,1,18,19],[8,11,3,2,5,4,13,9,0,7,6,1,12,19,18,15,16,17,10,14],[8,16,3,5,4,2,10,9,0,7,6,1,15,19,18,17,11,12,14,13],[8,12,3,2,4,5,14,9,0,7,18,15,11,19,6,16,17,1,13,10],[0,16,5,2,3,4,18,9,8,7,13,17,12,10,14,11,15,1,6,19]];
const I=Array.from({length:15},(_,i)=>C.indexOf(1<<i));
function par(x){let p=0;while(x){x&=x-1;p^=1;}return p;}
const used=new Set();
for(const P of copies){
 if(new Set(P).size!==20||P.some(i=>i<0||i>=20))throw Error("permutation");
 const B=A.map(m=>{
  const b=C.map((_,i)=>par(m&C[P[i]])^par(m&C[P[0]]));
  const n=I.reduce((s,w,i)=>s+b[w]*2**i,0);
  if(C.some((x,i)=>par(n&x)!==b[i])||b.reduce((s,x)=>s+x,0)!==10)
   throw Error("not physical and balanced");
  if(used.has(n))throw Error("repeat");
  used.add(n);return n;
 });
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
  if(B.reduce((s,m)=>s+par(m&(C[i]^C[j])),0)!==40)throw Error("distance");
}
if(used.size!==684)throw Error("length");
const cat=[[2,3,4,5],[7,9],[8],[0],[10,13,14],[6,18,19],[1,11,12,15,16,17]];
const sw=[0,1,3,2,5,4,6];
function orbit(m){
 const t=cat.map(L=>L.reduce((s,i)=>s+par(m&C[i]),0));
 if(t.reduce((a,b)=>a+b,0)!==10)return "";
 const u=t.map((n,i)=>cat[i].length-n);
 return [t,u,sw.map(i=>t[i]),sw.map(i=>u[i])].map(a=>a.join("")).sort()[0];
}
for(const key of ["0000226","0011116"]){
 let c=0;for(let m=0;m<32768;m++)c+=+(orbit(m)===key);
 if(c!==9||A.filter(m=>orbit(m)===key).length!==1)throw Error(key);
}
```

The obstruction is anchored in the same named ternary-shore structure that supports the smaller orbit design. It gives a precise next test: find a traded uniform block that avoids both scarce cut classes, rather than searching more permutations of the exhausted bank. All statements concern the finite folded language, not prime renewal.

## One local trade cannot remove either bottleneck from this specific seed

There are two separate scarce orbit types, not just one. Moreover, on this exact 76-mask seed, every nontrivial four-column Walsh trade touching one of its two scarce masks (15249 and 190) preserves **both** scarce multiplicities. The exhaustive replay below inspects all rectangles through either scarce mask and all four selectors. It permits even trades that introduce repeated outputs; restricting to simple banks cannot add any one-step escapes. This is only a one-step statement from this seed. The [19-block construction](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) uses other trade histories and is not subject to the nine-copy bound.

Append this to the preceding replay:
```js
const full=(1<<20)-1;
const evals=Array.from({length:32768},(_,m)=>C.reduce((s,x,i)=>s|(par(m&x)<<i),0));
const inverse=new Map(evals.map((v,i)=>[v,i]));
const seed=new Set(A), rare=["0000226","0011116"];
for(const a of [15249,190]){
 let nontrivial=0;
 for(const b of A)for(const c of A){
  if(a===b||a===c||b>=c)continue;
  const d=a^b^c;if(!seed.has(d))continue;
  const old=[a,b,c,d],u=evals[a^b],v=evals[a^c];
  for(let p=0;p<4;p++){
   let s=((p&1)?u:~u)&((p&2)?v:~v)&full;if(s&1)s^=full;
   const q=inverse.get(s);if(!q)continue;
   const z=old.map(n=>n^q);if(old.every(n=>z.includes(n)))continue;
   nontrivial++;
   for(const k of rare)if(z.filter(n=>orbit(n)===k).length!==old.filter(n=>orbit(n)===k).length)
     throw Error("scarcity profile changed");
  }
 }
 if(nontrivial!==12)throw Error("trade count");
}
```
