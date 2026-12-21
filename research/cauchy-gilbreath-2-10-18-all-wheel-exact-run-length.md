# The {2,10,18} prime-gap palette has exact all-wheel length 39

[Euclid's midpoint certificate](https://github.com/eliottcassidy2000/math/blob/8a5570a24b3ab4f8e37302f7cb2cf0176dd4a5cf/research/euclid-gilbreath-midpoint-barrier-fermat-wheel-cutoff.md) proves that normalized gap rows become binary at depth four for this palette. Here the *length* of any prime run with these gaps is uniformly bounded: above 17 it has at most **39 gaps**. Exactly **256** length-39 gap words pass every prime wheel. Each would occur infinitely often as actual consecutive-prime gaps under Dickson's conjecture. Unconditionally the largest observed length through ten million is nine, attained exactly at starts 2158547, 8008769, 8758877 (both endpoint primes inside the cutoff).

## A deterministic walk with exact balance

In every subword of any admissible run, writing a,m,b for counts of 2,10,18, one has |a−m|≤1 and |b−a|≤3. Modulo 3, the 18-step holds and the 2- and 10-steps must alternate as they move in opposite directions on the two allowed residues. Modulo 5 the 10-step holds and the 2 and 18 steps are opposite moves on a path of four residues (the allowed residues ordered along the 18-step). The path displacement is b−a. In particular the span of a length-L subword differs from 10L by at most 24, uniformly, not √L. These are arithmetic implications of the actual prime exclusions, not independent random gap colors.

## Wheels and sharpness

For W the product of a list of odd wheel primes, vertices are the invertible residues, with directed arcs +2,+10,+18 whenever the destination is invertible. A prime run entirely above the wheel primes follows this graph. Every phase of a wheel-admissible word occurs as a path; existence of a phase follows by choosing a missing residue for each prime and applying CRT. The factor 2 has no effect on admissibility because every offset is even. At W=1155,15015,255255,4849845 these graphs are acyclic, with longest path lengths 133,51,39,39 respectively. The third graph (through 17) therefore proves the actual-prime upper bound. With the fourth graph there are exactly 416 extremal paths counting phases, giving 256 words after forgetting phase. Every one of the 416 passes 23,29,31,37; larger primes cannot be filled by just 40 offsets. Example:
```
2,18,10,2,18,10,2,10,18,2,18,18,18,10,2,10,2,10,18,18,2,10,2,10,18,2,10,18,18,2,18,10,2,10,18,2,10,18,2
```
For conditional consecutiveness, choose a distinct auxiliary prime greater than the span for each unwanted even offset between the endpoints. Make that offset divisible by its assigned prime using CRT; none of the marked offsets then vanishes at that auxiliary prime. Also choose an odd start. On that progression the 40 marked affine forms remain admissible: primes dividing the progression modulus have no obstructions, and others see the original admissible offset residues. Dickson would realize simultaneous primality infinitely often, and the guarded intervening sites are then composite. The unconditional length cap does not assert a 39-gap consecutive occurrence, nor does the gap cooling statement prove Gilbreath's wall at prime 2.

## Deterministic replay

Kahn's algorithm removes every vertex, certifying acyclicity, and propagates the longest number of edges. Backtracking a length-L suffix requires only a predecessor whose longest-prefix label is at least L−1; this enumerates every phase exactly once.
```js
const G=[2,10,18], all=[3,5,7,11,13,17,19];
function wheel(P){
 const W=P.reduce((x,y)=>x*y,1);
 const ok=new Uint8Array(W), indeg=new Uint8Array(W), L=new Uint16Array(W);
 let n=0;
 for(let i=0;i<W;i++)if(P.every(p=>i%p!==0)){ok[i]=1;n++;}
 for(let i=0;i<W;i++)if(ok[i])for(const g of G){const v=(i+g)%W;if(ok[v])indeg[v]++;}
 const q=new Uint32Array(n); let end=0,best=0;
 for(let i=0;i<W;i++)if(ok[i]&&!indeg[i])q[end++]=i;
 for(let j=0;j<end;j++){
   const u=q[j];best=Math.max(best,L[u]);
   for(const g of G){const v=(u+g)%W;if(ok[v]){
     L[v]=Math.max(L[v],L[u]+1);if(!--indeg[v])q[end++]=v;
   }}
 }
 if(end!==n)throw Error("cycle");
 return {W,ok,L,best};
}
const expected=[133,51,39,39];
let last;
for(let j=4;j<=7;j++){
 last=wheel(all.slice(0,j));if(last.best!==expected[j-4])throw Error("depth");
}
const {W,ok,L,best}=last,extra=[23,29,31,37],seq=[],words=new Set();
let raw=0,good=0;
function back(v,left){
 if(!left){
   raw++; const a=seq.slice().reverse(), off=[0];
   for(const g of a)off.push(off.at(-1)+g);
   if(extra.every(p=>new Set(off.map(x=>x%p)).size<p)){good++;words.add(a.join());}
   return;
 }
 for(const g of G){const u=(v+W-g)%W;if(ok[u]&&L[u]>=left-1){
    seq.push(g);back(u,left-1);seq.pop();
 }}
}
for(let v=0;v<W;v++)if(L[v]===best)back(v,best);
if(raw!==416||good!==416||words.size!==256)throw Error("census");
const N=10000000, composite=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!composite[p])
 for(let k=p*p;k<=N;k+=p)composite[k]=1;
let prev=2,run=0,start=2,max=0,starts=[];
for(let p=3;p<=N;p+=2)if(!composite[p]){
 if(G.includes(p-prev)){
   if(!run)start=prev;run++;
   if(run>max){max=run;starts=[start];}else if(run===max)starts.push(start);
 }else run=0;
 prev=p;
}
if(max!==9||String(starts)!=="2158547,8008769,8758877")throw Error("prime scan");
```

Archive crossings: the [maximum-survival lane theorem](https://github.com/eliottcassidy2000/math/blob/14ab1806f9a8ad62e9bddb70fab6b3e6b6d520e8/research/gilbreath-binary-lane-exact-maximum-survival.md) distinguishes the whole cone base from the parity mask; the [odd-cap-seven certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md) supplies the precedent for exact integer cooling rather than a mod-2 proxy; [marked interior composites](https://github.com/eliottcassidy2000/math/blob/3f525a72791960e6b2db6cd7d06f4011a81ccea8/research/fermat-gilbreath-hundred-panels-interior-composite-marks.md) distinguish a position guard from a primality claim. Here the new object is a whole-path wheel census, separate from all three local readouts.
