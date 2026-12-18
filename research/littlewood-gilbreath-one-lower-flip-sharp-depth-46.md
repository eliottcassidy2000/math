# The sharp depth-46 aperture survives one extra lower flip

The [sharp top-only depth-46 result](https://github.com/eliottcassidy2000/math/blob/cb430ef4918110e645a5ad3ef596f3f9adaa6617/research/gilbreath-fully-marked-minimum-inverse-wheel-13-depth-46.md) remains an exact obstruction for the unscaled minimum fragmented driver after allowing **one extra lower inverse flip**. The extra freedom does add two fully admissible offset patterns at depth 46. It does not permit prime-labelled tapes at any greater depth. Admissible means each prime misses a residue of the offset set, not that a simultaneous prime translation is known.

Use the [single frozen offset recurrence](https://github.com/eliottcassidy2000/math/blob/3b964ca9cb876a24352ece42f47a693d006b1bfb/research/littlewood-gilbreath-single-lower-sign-and-seven-anchored-wheel-phases.md): the only possible extra flip is in row 1, at inverse move j; subsequent increments gain C=2^(d−j). Change the wheel to 15015. Keep unflipped states and post-flip states separated by C; as before, allowing a flip even on the last move is safe for an exclusion. All 60 phases are dead by step 51. For depths 47 through 54 the individual extinction steps are, respectively, 29,40,41,33,37,47,35,33.

## Why wheel-prime exceptions cannot help

Every half-gap h_j is odd. Consecutive half-gaps are distinct, and their absolute change is at least 4 except possibly at the very last inverse move. Four successive labels among the wheel primes {3,5,7,11,13} would use three positive odd half-gaps with sum at most 5. They would have to consist of three ones or the triple (1,3,1) in order to avoid an adjacent repeat. The first is impossible and the second uses two changes of magnitude 2 instead of at most one. Hence there are at most **three** exceptional prime labels, always at the far left. The d+1 labels then force at least d−4 unit moves *after* checking both partners of the rightmost gap. Every depth d≥55 hits the global 51-step extinction, and the individual phase counts above exclude 47 through 54. This argument is valid for actual prime labels, even if the exceptional primes themselves are used.

## Exact endpoint at 46

Screening all labels as units through 13 leaves four (flip index, top sign word) choices. One choice with flip 43 covers every residue mod 17, so is inadmissible. The no-flip choice and the two choices with flip 44 miss a residue at every prime ≤47; larger primes cannot be covered by 47 offsets. Thus there are exactly three admissible choices at the sharp depth in this enlarged sign family. This gives an arithmetic obstruction for a specific inverse model; it says nothing against Gilbreath for real consecutive primes.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function wheel(d,M,flip,strict=true){
 const P=Array.from({length:d+1},(_,e)=>1n<<BigInt(e)), U=BigInt(M), h=P[d]+1n;
 const mod=x=>Number((x%U+U)%U), allowed=Array.from({length:M},(_,x)=>gcd(x,M)===1);
 const hm=mod(h), all=new Map();
 for(let x=0;x<M;x++)if(allowed[x]&&(!strict||allowed[(x+2*hm)%M])) all.set(x*M+hm,[h,BigInt(x),""]);
 let B=all;
 const C=flip?P[d-flip]:0n;
 for(let j=1;j<d&&B.size;j++){
  const D=P[d-j]+(flip&&j>flip?C:0n), T=new Map(), dm=mod(D);
  for(const [key,[h,x,w]] of B){
   const q=key%M,z=(key-q)/M;
   for(const s of [-1,1]){
    const v=h+BigInt(s)*D;if(v<=0n)continue;
    const u=(q+s*dm+M)%M,y=(z+2*(M-u))%M;if(!allowed[y])continue;
    const code=y*M+u;
    if(!T.has(code)||T.get(code)[0]<v)T.set(code,[v,x,w+(s>0?"+":"-")]);
   }
  }
  B=T;
 }
 return B.size?[B.size,...B.values().next().value]:null;
}
function allPhaseSingleFlip(){
 const M=15015,P=60;let two=[1];while(two.length<P)two.push(2*two.at(-1)%M);
 const ok=Array.from({length:M},(_,a)=>gcd(a,M)===1);
 function move(A,D){let B=new Set();for(const z of A){const h=z%M,x=(z-h)/M;
 for(const s of [-1,1]){const u=(h+s*D+M)%M,y=(x+2*(M-u))%M;if(ok[y])B.add(y*M+u);}
 }return B;}
 const stats=[];
 for(let phase=0;phase<P;phase++){
 let h=(two[phase]+1)%M,A=new Set(), pools=[], died=null, ends=[];
 for(let x=0;x<M;x++)if(ok[x]&&ok[(x+2*h)%M])A.add(x*M+h);
 for(let j=1;j<=240;j++){
 const D=two[(phase-(j%P)+P)%P];
 pools=pools.map(([C,S])=>[C,move(S,(C+D)%M)]).filter(a=>a[1].size);
 if((j+1)%P===phase&&j>=60)ends.push([j,A.size,pools.length]);
 A=move(A,D);if(A.size)pools.push([D,A]);
 if(!pools.length&&!A.size){died=j;break;}
 }
 stats.push([phase,died,ends]);
 }
 return stats;
}
function words(d,M){
 const P=Array.from({length:d+1},(_,e)=>1n<<BigInt(e)), U=BigInt(M), h=P[d]+1n;
 const mod=x=>Number((x%U+U)%U), allowed=Array.from({length:M},(_,x)=>gcd(x,M)===1);
 const out=Array.from({length:d-1},()=>new Set());
 for(let flip=0;flip<=d-2;flip++){
 let B=[],hm=mod(h);for(let x=0;x<M;x++)if(allowed[x]&&allowed[(x+2*hm)%M])B.push([x,h,""]);
 const C=flip?P[d-flip]:0n;
 for(let j=1;j<d&&B.length;j++){
  const D=P[d-j]+(flip&&j>flip?C:0n), T=[];
  for(const [x,h,w] of B)for(const s of [-1,1]){
    const v=h+BigInt(s)*D;if(v<=0n)continue;
    const y=(x+2*(M-mod(v)))%M;if(allowed[y])T.push([y,v,w+(s>0?"+":"-")]);
  }
  B=T;
 }
 for(const a of B)out[flip].add(a[2]);
 }
 return out.map((a,i)=>[i,[...a]]).filter(x=>x[1].length);
}
function clearSmall(d,arr){
 let result=[];
 for(const [flip,W] of arr)for(const w of W){
 const C=flip?1n<<BigInt(d-flip):0n;
 let h=(1n<<BigInt(d))+1n,x=0n,L=[0n,2n*h];
 for(let j=1;j<d;j++){const D=(1n<<BigInt(d-j))+(flip&&j>flip?C:0n);
 h+=(w[j-1]==="+"?1n:-1n)*D;x-=2n*h;L.push(x);}
 let bad=[];
 for(let p=2;p<=L.length;p++){let prime=true;for(let k=2;k*k<=p;k++)if(p%k===0){prime=false;break;}
  if(prime&&new Set(L.map(x=>Number((x%BigInt(p)+BigInt(p))%BigInt(p)))).size===p)bad.push(p);}
 result.push([flip,w,bad]);
 }
 return result;
}
const Z=allPhaseSingleFlip();
if(Z.some(x=>x[1]===null)||Math.max(...Z.map(x=>x[1]))!==51)throw Error("wheel");
for(let d=47;d<55;d++)if(Z[d%60][1]>d-4)throw Error(d);
const p=clearSmall(46,words(46,15015));
if(String(p.map(([j,,b])=>[j,b.join()]))!=="0,,43,17,44,,44,")throw Error(JSON.stringify(p));
```
