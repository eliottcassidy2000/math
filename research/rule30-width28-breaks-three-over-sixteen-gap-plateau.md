# The exact 3/16 Rule 30 gap plateau breaks at width 28

For alternating-center Rule 30 with a free exterior, the sharp fraction of complete gaps having three zeros is 3/16 at widths 25, 26 and 27, by the [full width-25 graph](https://github.com/eliottcassidy2000/math/blob/f6e8c154fcf8f751aed76f56c4a3ea3ccf2adeb3/research/hadamard-rule30-width25-exact-both-rates-and-critical-cycles.md) and the [explicit width-27 return](https://github.com/eliottcassidy2000/math/blob/011c32488d2ee1e9cc14f3f71e59e26b182dd4f4/research/hadamard-rule30-width27-exact-gap-share-and-width26-time-bound.md). At width **28** the optimum is strictly smaller. Crucially, the test excludes **arbitrary mixtures** of the two width-25 maximizing loops; failing both pure periodic continuations would not suffice.

Use the integer potential P for weight 16·1{g=3}−3 on the exact width-25 gap graph. Its tight recurrent core consists of two 16-cycles with one common directed edge. At the end of that edge the two alternative 16-gap returns are
    
    A = 3424414134113411
    B = 1341411134113411

After filtering the mark, the common 25-site bank has 1,050 possibilities in the stabilized all-start scans. To see that it is safe, a critical vertex returns to itself in the deterministic width-25 graph under either pure cycle; consequently it is contained in the all-start bank after every number of laps. Stabilization after a marked rotation preserves this containment. There is no claim that an arbitrary initial strip starts in this bank.

Lift by both choices of one new outer bit whenever increasing width. At each width, take the union of the images of A and B using the genuine exterior-input transitions. The successive counts are `(input, A-image, B-image, union)`:

- Width 26: (2100,1127,1127,1127), then (1127,1127,0,1127).
- Width 27: (2254,1526,0,1526), then (1526,1526,0,1526).
- Width 28: (3052,0,0,0).

Both equal-size steps have exact containment, so they guarantee an invariant bank, not just matching cardinalities. For a width-28 walk with tight projection, after one return at the common vertex its width-26 restriction lies in the invariant 1127-state bank. After a second return its width-27 restriction lies in the 1526-state bank. A third complete return is impossible. This proof covers every order of A and B.

For a quantitative, deliberately conservative bound, a consecutive run of tight edges visits each outside vertex at most once: a repeat would give a tight cycle outside the classified core. It can meet the core in at most one interval, since leaving and later returning would also produce a tight cycle off the core. The core interval has at most 15 edges before the common vertex, fewer than three full 16-edge returns, and at most 15 after the final visit, so its length is at most 62. Thus no run of 23,632 consecutive edges can be entirely tight (there are 23,568 graph vertices; counting an extra entrance/exit edge gives the conservative cutoff). Each disjoint block of 23,632 complete gaps therefore loses at least one integer unit of potential slack. With K three-zero gaps among m complete gaps, we get

    16K − 3m ≤ 91 − floor(m/23632).

In particular the limiting upper bound is 3/16−1/(16·23632), not claimed sharp. This remains a necessary strip bound under alternation, not a proof about whether the fixed single-impulse center alternates.

## Standalone bank replay

The exact width-25 all-start scan initializes two bitsets with every strip word allowed. After the initial full period, the pure-period maps are iterated on sparse sorted lists until the inclusion stabilizes. The two common banks appear at rotations (6,0) and (7,1); the second is the joint branch point above. To match the graph's start, an observed mark is filtered and advanced before consuming the zeros of the next gap.

```js
function exact(start,stop,w,word){
 const bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 const N=2**w,H=N/2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|e)))&M;
 let A=new Int32Array(N>>>5),B=new Int32Array(N>>>5);A.fill(-1);const out=[];
 for(let j=start;j<stop;j++){
  let n=0;B.fill(0);const parity=bits[j%bits.length]?0xaaaaaaaa:0x55555555;
  for(let i=0;i<A.length;i++){
   let u=A[i]&parity;
   while(u){
    const s=32*i+31-Math.clz32(u&-u),a=F(s,0,0),b=F(s,0,H);u&=u-1;
    let z=F(a,1,0),k=z>>>5,q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(a,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,0);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
   }
  }
  [A,B]=[B,A];out.push(n);if(!n)break;
 }
 const states=[];for(let i=0;i<A.length;i++){let u=A[i];while(u){states.push(32*i+31-Math.clz32(u&-u));u&=u-1;}}return {states,out};
}

function blockSteps(w){
 const H=2**(w-1),M=2**w-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|e)))&M;
 function next(S,bit){const N=new Set();for(const s of S)if((s&1)===bit){const a=F(s,0,0),b=F(s,0,H);N.add(F(a,1,0));N.add(F(a,1,H));N.add(F(b,1,0));N.add(F(b,1,H));}return [...N].sort((a,b)=>a-b);}
 function trace(S,word){const out=[];for(const g of word){S=next(S,1);out.push(S);for(let j=0;j<+g;j++)S=next(S,0);}return {states:S,out};}
 return {next,trace};
}
function stable(w,word){
 const L=[...word].reduce((s,g)=>s+ +g+1,0),{trace}=blockSteps(w);
 let S=exact(0,L,w,word).states;
 for(let i=0;i<50;i++){let r=trace(S,word);if(!r.states.length||r.states.length===S.length)return r;S=r.states;}
 throw Error("no convergence");
}
function checkWidths(S,A,B){
 let X=S.map(BigInt),rows=[];
 for(let w=26;w<=28;w++){
  const H=1n<<BigInt(w-1),M=2n*H-1n;
  const F=(s,c,e)=>(((s<<1n)|c)^(s|((s>>1n)|e)))&M;
  function next(X,b){b=BigInt(b);const Y=new Set();for(const s of X)if((s&1n)===b){
   const a=F(s,0n,0n),d=F(s,0n,H);
   Y.add(F(a,1n,0n));Y.add(F(a,1n,H));Y.add(F(d,1n,0n));Y.add(F(d,1n,H));
  }return [...Y];}
  function run(X,word){for(const g of word){for(let i=0;i<+g;i++)X=next(X,0);X=next(X,1);if(!X.length)break;}return X;}
  X=X.flatMap(s=>[s,s+H]);const h=[];
  for(let t=0;t<40;t++){
   const a=run(X,A),b=run(X,B),Y=[...new Set([...a,...b])];
   h.push([X.length,a.length,b.length,Y.length]);const P=new Set(X);
   if(Y.some(z=>!P.has(z)))throw Error("not nested");
   const done=Y.length===X.length||!Y.length;X=Y;if(done)break;
  }
  rows.push([w,h]);
 }
 return rows;
}
const a="4113411342441413",b="1134141113411341",A=a.slice(7)+a.slice(0,7),B=b.slice(1)+b.slice(0,1);
const x=stable(25,a),y=stable(25,b),S=x.out[7];
if(A!=="3424414134113411"||B!=="1341411134113411"||S.length!==1050||JSON.stringify(S)!==JSON.stringify(y.out[1]))throw Error("shared branch");
if(x.out[6].length!==1357||JSON.stringify(x.out[6])!==JSON.stringify(y.out[0]))throw Error("shared prior vertex");
const r=checkWidths(S,A,B);
if(JSON.stringify(r)!=='[[26,[[2100,1127,1127,1127],[1127,1127,0,1127]]],[27,[[2254,1526,0,1526],[1526,1526,0,1526]]],[28,[[3052,0,0,0]]]]')throw Error("bank replay");
```
