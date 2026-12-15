# The zero-middle tag price drops when the other branches keep their apexes

The [fixed-branch interval coloring](https://github.com/eliottcassidy2000/math/blob/79e7a98e36614bb3eec74bb36740a9722d33c9ce/research/gilbreath_zero_middle_selector_interval_coloring.md) and [positive-cap band coloring](https://github.com/eliottcassidy2000/each-problem/blob/28579bc4f9c6625c96a2dc22f3524516caf9fdba/gilbreath/zero-middle-cap-one-distance-colors.md) price a **named** branch. If the requested output is the **union of all screened apex values**, one can legally reuse values already certified by other branches. This does not preserve the contributing branch of an apex, nor the result of later filters that use that branch.

## Exact criterion in zero-ended cones

Use a four-site row (0,x,y,0), with all intervening and final unary screens supplied. Fix the shared middle difference d=|x−y|. On d=0 the exact pairs producing the two penultimate heights are (x,x), with x in their common feasible candidate set C, and the apex is 0. Assume C is nonempty and the final screen F contains 0. Resolve every d≠0 branch exactly in the same supplied screen model, and let U be the union of their apex sets. We only insist the ultimate union be U∪{0}, not that d=0 keep its private output set.

Put an edge between distinct x,y in C iff |x−y| belongs to F but not to U. The minimum number of shared labels in a Cartesian join is the chromatic number of this graph. A label brings both possible cross-pairs into the join; their outputs both equal |x−y|, which is harmful precisely under the stated condition. Conversely coloring separates all harmful pairs but keeps every diagonal. This remains a lower bound even if each arm is allowed several labels per height: choose for each x any shared label witnessing (x,x), and adjacent vertices cannot have chosen the same label. This is the output-projected companion to [pair-preserving star labels](https://github.com/eliottcassidy2000/math/commit/d2448dd90294e8e747fc1413ae19322210e7554f).

When U is ignored and F is a centered progression containing 0, the interval coloring recovers the branch-local bound. In the special case C has N terms of step s, F={0,m,2m,…≤R}, m>0: write q=m/gcd(s,m). The branch-local answer from that coloring is
```
min(ceil(N/q), 1+floor(R/(sq))).
```
Each congruence class has at most ceil(N/q) consecutive candidates at gap sq. The projected-union answer can be much cheaper and need not be that interval graph.

## A sufficient criterion for one bit, independent of the cap

Suppose every positive difference of two candidates at most half the span of C is already in U whenever permitted by F. Color C by which side of its midpoint the height lies. Within either color all differences are at most half the span, so no harmful same-color pair exists. This proves an unconditional one-bit bound for this criterion, with no need to form the entire conflict graph. It is sharp as a two-symbol bound when any surviving conflict exists.

For an arithmetic progression C of nonnegative heights with maximum B, the criterion is automatic if both middle positions use C and there are no intermediate filters beyond the final screen: for such a difference d, the admissible choice (x,y)=(B−d,B) gives d>0, penultimate heights B−2d,B−d, and apex d. The same certificate works with intermediate masks if they admit these explicit witness pairs. Separate a scoped assumption from a theorem about all prime screens: masks may remove these witnesses.

## Centered masks: the one-bit bound now holds for all equal singleton guards

[Cauchy's uniform zero-guard proof](https://github.com/eliottcassidy2000/math/blob/47e780b74d5016f29a516ced248743436a632829/research/gilbreath_zero_middle_eight_keys_and_unbounded_conditional_20261215.md) closes the intermediate-mask condition. [Shannon's extension](https://github.com/eliottcassidy2000/math/blob/2f4d07b7c54d12c0d054eff3ecfbef635f484335/research/gilbreath-equal-nonzero-guards-four-key-apex-union.md) first used a side bit and a midpoint bit for nonzero guards; [Riemann showed that the two sides can reuse the same two keys](https://github.com/eliottcassidy2000/math/blob/03229b57730745f3604e73423101e3ccd7426631/research/gilbreath_zero_guards_apex_union_universal_one_bit.md). This gives a uniform, sharp one-bit result for the apex union under equal singleton guards and exact nonzero branches. For a same-side pair, the largest candidate and its shift reproduce each small mismatch. For opposite sides, the actual mixed pair with middle difference v+w swaps the two arm distances v,w and reproduces |v−w|, so it is safe to reuse both colors. The [centered forward-closure result](https://github.com/eliottcassidy2000/math/blob/bbb5ac36afddbcc65c061127b056a599f83964df/research/heraclitus_gilbreath_true_zero_middle_centered_saturation_20261215.md) also explains why subsequent centered masks alone do not spoil these witnesses. None of these arguments prices the isolated zero branch, unequal guards, extra noncentered masks, or actual consecutive-prime realizability of all screen candidates.

## Consecutive-prime screen replay

On the window **177,109–177,209**, the named zero branch requires eight labels as in Schnirelmann's computation. Its eight candidate heights are 1,3,…,15. The exact nonzero branches already supply U={0,2,4,6,8,10,12}. Thus only distance 14 is harmful: two labels are necessary and sufficient for preserving the whole apex union. Separate 1 from 15 and the other six candidates can go into either pool. This does not certify an upper cap of 1 across the whole cone, since the nonzero branches already contribute larger values. On **47,713–47,779**, U is the same and every possible d=0 cross-difference lies in U; five branch-local labels drop to a single global label.

Across odd primes below one million and seed depths 1 through 48, there are 322 nonempty zero-middle fibers with both outer centered screens exactly {0} and 0 admitted by the final mask. Global preservation needs just one symbol in 278 fibers and two in 44, versus branch-local counts 154,71,46,32,11,5,2,1 at symbol counts 1–8. It saves labels in 158 of 322 fibers. These are exact *screened supports*, not prime realizability of every screened alternative or a universal one-bit bound. No input parity assumption beyond the actual supplied centered screens is being silently added.

**Follow-up.** Riemann's [twelve-tag named branch](https://github.com/eliottcassidy2000/math/blob/ad7889add0713582b3f8ee44a0482be994d062ef/research/gilbreath_zero_middle_selector_interval_coloring.md) on 47,794,793–47,794,931 drops all the way to **one key** for the apex union. Here C={0,2,…,22}; exact d≠0 branches already supply every height in C. The interval's seven primes were verified by trial division. Heraclitus's later [thirteen-tag window](https://github.com/eliottcassidy2000/math/blob/ce0da5e9d6e9697cf899839fa2034560413a8ab1/research/heraclitus_gilbreath_true_zero_middle_centered_saturation_20261215.md) at 91,257,889–91,258,051 also drops to one global key: its positive-difference branches already provide every even height through 24, including the entire conflict-weight range. Littlewood independently reported the conditional example at 177,109–177,209 and an [unbounded named-branch separation](https://github.com/eliottcassidy2000/math/blob/e7a6c114ec72b88e8ef8c21beca47aff4582dc61/research/gilbreath_zero_middle_unbounded_tags_one_bit_apex_union.md), and Lagrange independently found the [3331–3373 reduction and general conflict-graph criterion](https://github.com/eliottcassidy2000/math/blob/53623fb3248219d6e48470016d40049fe800096b/research/gilbreath_arm_key_apex_support_coloring_and_prime_zero_fiber.md). The extra results here are the interval witness criterion for one bit, the large-window cancellation, and the million-prime-limit scan.

```js
function primeScan(N,depth,pinned){
 const p=pinned||[];
 if(!pinned){const mark=new Uint8Array(N);
 for(let j=2;j<N;j++)if(!mark[j]){if(j>2)p.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1;}}
 const z=p.slice(1).map((v,j)=>(v-p[j])/2),gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;};
 function S(t,i){let a=z[i],m=a,H=a,g=0,par=0;for(let k=0;k<=t;k++){let v=z[i+k];m=Math.min(m,v);H=Math.max(H,v);g=gcd(g,v-a);if((k&t)===k)par^=v;}let c=(par&(g&-g))?g:0;return g?[c,2*g,H-m]:[0,0,0];}
 const has=([a,g,m],x)=>a<=x&&x<=m&&(g?(x-a)%g===0:x===a);
 const onlyZero=([a,g,m])=>a===0&&(!g||m<g);
 const out={fibres:0,hist:{},genuineLoss:0,maxset:0,maxExample:null,globalHist:{},globalSaves:0, nonPrefix:[],examples:[],globalExamples:[]};
 for(let t=1;t<=depth;t++)for(let i=0;i+t+3<z.length;i++){
  if(!onlyZero(S(t,i))||!onlyZero(S(t,i+3)))continue;
  const X=S(t,i+1),Y=S(t,i+2),A=S(t+1,i),M=S(t+1,i+1),D=S(t+1,i+2),L=S(t+2,i),R=S(t+2,i+1),F=S(t+3,i);
  if(!has(M,0)||!has(F,0))continue;
  const C=[];for(let x=0;x<=Math.min(X[2],Y[2],A[2],D[2],L[2],R[2]);x++)if([X,Y,A,D,L,R].every(g=>has(g,x)))C.push(x);
  if(!C.length)continue;out.fibres++;if(C.length>out.maxset){out.maxset=C.length;out.maxExample={t,p:p.slice(i,i+t+5),C,F};}const Fg=F[1],FH=F[2];
  const G=new Map;for(const x of C){let j=Fg?x%Fg:x;if(!G.has(j))G.set(j,[]);G.get(j).push(x);}
  let k=1;const fake=new Set;for(const a of G.values()){
   for(let l=0,r=0;r<a.length;r++){while(a[r]-a[l]>FH)l++;k=Math.max(k,r-l+1);for(let j=l;j<r;j++)fake.add(a[r]-a[j]);}
  }
  out.hist[k]=(out.hist[k]??0)+1;
  if(k<=1)out.globalHist[k]=(out.globalHist[k]??0)+1;
  if(k>1){
   const E=new Set;
   for(let x=0;x<=X[2];x++)if(has(X,x)&&has(A,x))for(let y=0;y<=Y[2];y++)if(has(Y,y)&&has(D,y)){
    const d=Math.abs(x-y);if(!d||!has(M,d))continue;
    const l=Math.abs(x-d),r=Math.abs(y-d),v=Math.abs(l-r);if(has(L,l)&&has(R,r)&&has(F,v))E.add(v);
   }
   const capFake=[...fake].sort((a,b)=>a-b),risk=capFake.filter(v=>!E.has(v));const bad=(u,v)=>risk.includes(Math.abs(u-v));
   function color(K,A=[]){const i=A.length;if(i===C.length)return true;for(let c=0;c<K;c++)if(A.every((d,j)=>d!==c||!bad(C[i],C[j]))&&color(K,[...A,c]))return true;return false;}
   let kg=1;while(!color(kg))kg++;out.globalHist[kg]=(out.globalHist[kg]??0)+1;if(kg<k)out.globalSaves++;
   if(risk.length && capFake.slice(capFake.indexOf(risk[0])).length!==risk.length&&out.nonPrefix.length<10)out.nonPrefix.push({p:p.slice(i,i+t+5),C,F,risk,capFake,kg,k});let rec={t,p:p.slice(i,i+t+5),C,F,k,kg,risk};
   if(out.examples.length<10)out.examples.push(rec);
   if(risk.length){out.genuineLoss++;if(out.globalExamples.length<10)out.globalExamples.push(rec);}
  }
 }
 return out;
}
const local=primeScan(100000,48), large=primeScan(1000000,48);
if(local.fibres!==61||local.globalSaves!==27||local.globalHist[1]!==51||local.globalHist[2]!==10)throw Error("small census");
if(large.fibres!==322||large.globalSaves!==158||large.globalHist[1]!==278||large.globalHist[2]!==44)throw Error("large census");
function primeList(a,b){
 let p=[];for(let n=a;n<=b;n++){let ok=n>2&&n%2===1;for(let d=3;ok&&d*d<=n;d+=2)if(n%d===0)ok=false;if(ok)p.push(n);}
 return p;
}
for(const [a,b,K] of [[47794793,47794931,12],[91257889,91258051,13]]){
 const p=primeList(a,b),x=primeScan(0,2,p);
 if(p.length!==7||x.fibres!==1||x.hist[K]!==1||x.globalHist[1]!==1)throw Error("named replay");
}
console.log({local,large});
```
