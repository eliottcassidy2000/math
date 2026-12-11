# Exact carry automaton for all-length one-count guards

The [fixed-suffix collision equation](kaczynski_chanpak_all_one_guard_saves_nine_triangles_20261211.md) and [Euler's extensions through r=13](https://app.slack.com/archives/C0CR5PHT4LR/p1796971269701669) can be decided without a chosen 4-adic depth, a range cutoff, or an odd-modulus period search. A one-state carry with eventual periodicity classifies every guard length for any fixed suffix pair. For **r=14** it gives only L=1,2,3 as failures, so **k−15 all-one guard triangles suffice for each k≥19**, saving 42 vertices relative to the zero guard. For **r=15**, the exact short-failure set is again {1,2,3}; thus **k−16 guards suffice for k≥20**, saving 45 vertices. This is a uniform fixed-guard theorem, not a solution of the adaptive one-triangle problem.

With r=k−L−1, a collision forces the same prefix by the earlier interval proof. Let its address be P, least significant digit e, and let B,C,ΔR,ΔA be the differences of suffix address, reversed address, quadratic sum, and seam adjacency respectively. Ignore pairs with ΔA≠0 mod9. Put
  D=3C,   Z=B−3ΔR−ΔA/3.
Then the exact condition is D P=Z+2B·4^L. We require P's L+1 base-four digits to be binary and have least significant digit e. D is nonzero, possibly negative.

Write D=2^v d with d odd, and u=ceil(v/2). Test 1≤L≤u directly. For L>u the equation first requires 2^v|Z. After dividing, put c₀=Z/2^v and K=2B·4^u/2^v. The lower m=L−u digits are then extracted by the unique carry rule
  p_i ≡ d·c_i (mod4), p_i∈{0,1};  c_(i+1)=(c_i−d p_i)/4.
The equality d^−1≡d mod4 for odd d justifies the first rule. Reject a run if its first digit differs from e or any produced digit is 2 or 3. At each m≥1 the remaining top u+1 digits have unique candidate (c_m+K)/d; accept that length precisely when it is a nonnegative integer with an allowed top word. Since |c_(i+1)|≤(|c_i|+|d|)/4, the carry stays in a finite interval. The run therefore either dies or cycles. The accepted lengths for each suffix pair form an explicitly finite set plus a finite union of arithmetic progressions; a cycle need only remember those accepting steps that occurred on the repeated orbit. This works without an asymptotic test at a preselected digit count.

At r=14 the replay checks 36,404,461 pairs across the two last-prefix bits, no accepted cycles, and the only bad L are 1,2,3. The latest possible transient/cycle-detection visit is at most 48 steps in this replay. At r=15 there are 142,024,344 tested pairs, at most 48 carry steps and no accepted cycles. At r=13 it independently confirms Euler's short-failure set {1,2,3}. Listing an exact periodic failure set for every r is not a claim that some uniform r-independent depth works.

~~~js
const u4=n=>((n%4)+4)%4;
function pack(r){
 const a=new Array(1<<r);
 for(let n=0;n<a.length;n++){
  let B=0,C=0,R=0,A=0,e=0,last=0;
  for(let j=0;j<r;j++){let d=(n>>(r-1-j))&1;if(j===0)e=d;
   if(d){R+=B;A+=last;C+=4**j;}B=4*B+d;last=d;}
  a[n]=[B,C,R,A+last,e,n];
 }return a;
}
function digits(P,count,e=-1){
 if(P<0||!Number.isInteger(P)||P>=4**count||(e>=0&&P%4!==e))return false;
 for(;P;P=Math.floor(P/4))if(P%4>1)return false;return true;
}
function analyze(r){
 const words=pack(r), failure=new Map(), cycles=[];let pairs=0,run=0,maxOrbit=0;
 const set=(L,e,x,y,tag)=>{if(!failure.has(L))failure.set(L,[e,x[5].toString(2).padStart(r,"0"),y[5].toString(2).padStart(r,"0"),tag]);};
 for(let e=0;e<2;e++){
  let bins=Array.from({length:9},()=>[]);for(let x of words)bins[(x[3]+e*x[4])%9].push(x);
  for(let a of bins)for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
   const x=a[i],y=a[j],B=y[0]-x[0],D=3*(y[1]-x[1]),Z=B-3*(y[2]-x[2])-(y[3]-x[3]+e*(y[4]-x[4]))/3;
   pairs++;
   let v=0,d=D;while(d%2===0){v++;d/=2;}let u=Math.ceil(v/2),power=1;
   for(let L=1;L<=u;L++){power*=4;let num=2*B*power+Z;
    if(Number.isSafeInteger(num)){if(digits(num/D,L+1,e))set(L,e,x,y,"short");}
    else {let n=2n*BigInt(B)*4n**BigInt(L)+BigInt(Z),den=BigInt(D);
      if(n%den===0n&&digits(Number(n/den),L+1,e))set(L,e,x,y,"short");}
   }
   if(Z%2**v)continue;
   let h=Z/2**v,K=2*B*4**u/2**v,m=0,seen=null,accepted=[];
   while(true){
    let bit=u4(u4(h)*u4(d));
    if(bit>1||(!m&&bit!==e))break;
    h=(h-d*bit)/4;m++;
    if(digits((h+K)/d,u+1)){set(m+u,e,x,y,"orbit");accepted.push(m);}
    if(m===24)seen=new Map();
    if(seen){
      if(seen.has(h)){let start=seen.get(h), period=m-start; for(let j of accepted)if(j>start)cycles.push([e,x[5],y[5],period,j+u,h]);break;}
      seen.set(h,m);
    }
   }
   maxOrbit=Math.max(maxOrbit,m);
  }
 }
 return {r,pairs,maxOrbit,cycles,bad:[...failure.entries()].sort((a,b)=>a[0]-b[0])};
}
const ans=analyze(14);
if(ans.pairs!==36404461||ans.bad.map(e=>e[0]).join(",")!=="1,2,3"||ans.cycles.length)
 throw Error("unexpected guard result");
const ans15=analyze(15);
if(ans15.pairs!==142024344||ans15.bad.map(e=>e[0]).join(",")!=="1,2,3"||ans15.cycles.length)
 throw Error("unexpected fifteen-bit guard result");
~~~
Number arithmetic is exact in the recurrence for these ranges: c,d and K fit in the word bounds and the product modulo 4 reduces its operands first. The few large direct short numerators are recomputed with BigInt.
