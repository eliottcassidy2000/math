# Depth 72 is the sharp all-prime admissibility horizon with two lower flips

For the minimum unscaled fragmented Gilbreath driver (2^d+1,2^(d−1),…,2), allow arbitrary top inverse signs and at most two lower plus signs. The [admissible depth-72 construction](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md) is now **sharp without a depth limit**: at every d≥73 there is no all-prime labeling. Nor is there a fully admissible offset pattern there. The witness at 72 is admissible, not proved to have an all-prime translate, much less a consecutive-prime translate.

## Row-one flips: close the 17-wheel, then test its remaining exceptions

The [13-wheel infinite phases](https://github.com/eliottcassidy2000/math/blob/6647c084a344ad35136a033f70a356b87de41e22/research/gilbreath-two-lower-signs-eight-infinite-13-wheel-phases.md) do not survive adding 17. Set M=255255, with order 120 for 2. A state records the current label x, half-gap h, accumulated row-one excess C and used flip count. Both initial partner labels must be units. At each step with D=2^(d−j) use h'=h±(D+C), x'=x−2h'. A flip increments C by D after this step. Even allowing positivity to fail, and permitting a flip on the last move as an upper bound, **all 120 phases go empty by move 111**.

At most four actual wheel primes (3,5,7,11,13,17) could occur at the far left. Five of them would span at most 14, but their four positive odd half-gaps have adjacent values different and therefore sum to at least 8. That would require span at least 16. Hence d−5 moves after the two initial labels must have unit labels. The 111-step bound excludes all d≥116. The individual phases between 73 and 115 leave only depths 73,74,75,76,77,81,82,83,88,89,95.

At these eleven depths, propagate actual positive half-gaps and allow the last four labels to be the small primes themselves. There are **24** surviving offset words after merging translation residues, all with no small prime seen. Each covers all residues at p=19 or p=23 (some have further obstructions). For any all-prime translate, a multiple of that prime would have to be the prime itself. Place it at each offset in turn, discard placements with a supposedly unit label ≤17, and one of 3 or 5 then divides another label. Thus none of the 24 can be all prime, even with the larger exceptional prime. An admissible word had to survive the wheel as units and miss a residue at 19 and 23, so it is excluded as well.

## Why deeper flips do not affect the bound

As in the [13-wheel depth analysis](https://github.com/eliottcassidy2000/math/blob/6647c084a344ad35136a033f70a356b87de41e22/research/gilbreath-two-lower-signs-eight-infinite-13-wheel-phases.md), a deeper first flip forces a second in the next column one row above; row ≥3 forces a third. The row-2 then row-1 case starts no earlier than d−5, since its uncompensated row-one excess becomes negative four moves later. At d≥73 the first 50 moves therefore have no flips. The [top-only 13-wheel](https://github.com/eliottcassidy2000/math/blob/cb430ef4918110e645a5ad3ef596f3f9adaa6617/research/gilbreath-fully-marked-minimum-inverse-wheel-13-depth-46.md) kills that anchored prefix by 50 moves. The possible small primes at the left cannot affect those first 50 moves, by the bound above. This covers all two-flip positions.

## Replay

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function twoPhase(M,P,Tmax){
 let two=[1];while(two.length<P)two.push(2*two.at(-1)%M);
 const ok=Array.from({length:M},(_,a)=>gcd(a,M)===1), units=ok.map((u,i)=>u?i:-1).filter(i=>i>=0),stats=[];
 for(let phase=0;phase<P;phase++){
 let h=(two[phase]+1)%M,A=new Map(),died=null,ends=[],max=0;
 A.set(0,new Set(units.filter(x=>ok[(x+2*h)%M]).map(x=>x*M+h)));
 for(let j=1;j<=Tmax;j++){
 const D=two[(phase-(j%P)+P)%P], B=new Map();
 function add(t,z){let S=B.get(t);if(!S)B.set(t,S=new Set());S.add(z);}
 for(const [tag,S] of A){
   const b=Math.floor(tag/M),C=tag%M,V=(C+D)%M;
   for(const v of S){const h=v%M,x=(v-h)/M;
    for(const s of [-1,1]){const u=(h+s*V+M)%M,y=(x+2*(M-u))%M;if(!ok[y])continue;
      const w=y*M+u;add(tag,w);if(b<2)add((b+1)*M+V,w);
    }
   }
 }
 A=B;if(!A.size){died=j;break;}
 if((j+1)%P===phase)ends.push(j+1);
 max=Math.max(max,[...A.values()].reduce((a,z)=>a+z.size,0));
 }
 stats.push([phase,died,ends,max]);
 }
 return stats;
}

function exactTwo(d,M=255255,checkDepth=4){
 const P=Array.from({length:d+1},(_,e)=>1n<<BigInt(e)), U=BigInt(M), h=P[d]+1n;
 const mod=x=>Number((x%U+U)%U), allowed=Array.from({length:M},(_,x)=>gcd(x,M)===1);
 let A=[];const Hmod=mod(h), small=[3,5,7,11,13,17], end=[];
 for(let x=0;x<M;x++)if(allowed[x]&&allowed[(x+2*Hmod)%M])A.push([x,h,0n,0,"",[],null]);
 for(let j=1;j<d&&A.length;j++){
   const z=P[d-j],B=[];
   for(const [x,h,C,b,w,F,actual] of A)for(const s of [-1,1]){
    const v=h+BigInt(s)*(z+C);if(v<=0n)continue;
    const y=(x+2*(M-mod(v)))%M;
    let av=actual===null?null:actual-2n*v;
    if(actual!==null){if(!small.includes(Number(av)))continue;}
    else if(!allowed[y]){
      if(d-j>checkDepth||!small.includes(y))continue;
      av=BigInt(y);
      if(v*2n+av<=17n)continue;
    }
    const V=[y,v,C,b,w+(s>0?"+":"-"),F,av];B.push(V);
    if(j<d-1&&b<2)B.push([y,v,C+z,b+1,V[4],[...F,j],av]);
   }
   A=B;
 }
 return A.filter(x=>x[4].length===d-1);
}
function offsets(d,w,F){
 let h=(1n<<BigInt(d))+1n,x=0n,C=0n,L=[2n*h,x];
 for(let j=1;j<d;j++){const D=1n<<BigInt(d-j);h+=(w[j-1]==="+"?1n:-1n)*(D+C);x-=2n*h;L.push(x);if(F.includes(j))C+=D;}
 return L;
}
function badPrimes(L){
 let bad=[];for(let p=2;p<=L.length;p++){let k=2;for(;k*k<=p&&p%k;k++);if(k*k<=p)continue;
 const D=BigInt(p);if(new Set(L.map(x=>(x%D+D)%D)).size===p)bad.push(p);}
 return bad;
}
function census(d){
 const A=exactTwo(d);let S=new Map();
 for(const [x,h,C,b,w,F,ac] of A){const L=offsets(d,w,F), key=[w,F].join(),bad=badPrimes(L);
 const special=ac!==null?L.map(z=>z+ac-L.at(-1)).filter(z=>z<=17n).map(String):null;
 if(special||!S.has(key))S.set(key,[w,F,bad,special]);
 }
 return [...S.values()];
}
const M=255255,P=120;
const exits=twoPhase(M,P,200);
if(exits.some(a=>a[1]===null)||Math.max(...exits.map(a=>a[1]))!==111)throw Error("wheel");
const candidates=[];
for(let d=73;d<=115;d++)if(exits[d%P][1]>d-5)candidates.push(d);
if(String(candidates)!=="73,74,75,76,77,81,82,83,88,89,95")throw Error(candidates);
let count=0;
for(const d of candidates){
 for(const [w,F,bad,small] of census(d)){
  count++;if(small!==null||!bad.length)throw Error([d,w,F,bad,small]);
  const L=offsets(d,w,F),p=BigInt(bad[0]);
  for(const u of L){
   const Y=L.map(a=>a+p-u);
   if(Y.at(-1)<=17n)continue;
   if(![3n,5n].some(q=>Y.some(y=>y!==q&&y%q===0n)))throw Error([d,w,F]);
  }
 }
}
if(count!==24)throw Error(count);
```
