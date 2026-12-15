# Two named mod-five checks determine the new 282-gap guard strip

No folded height is supplied in this finite arithmetic certificate. Let \(P_j\) be the consecutive-prime sequence indexed relative to \(P_0=436273291\), immediately after the gap 282. Keep the ordered **raw prime residues modulo 64** on the source slots \(-22\ldots246\), their strict increasing order, and the four exact labels
\[
 (P_{-22},P_{-1},P_0,P_{246})=(436272569,436273009,436273291,436278313).
\]
Exclude multiples of 3 at all slots. Exclude multiples of 5 **only at +23 and +27**, whose actual labels are 436273681 and 436273861.

**Result.** Exactly 72 increasing integer lifts obey those data. Their entire rows agree by depth **41**, so all of their depth-235 heights at ending offsets +213…+246 agree, not just the two needed marks at +220 and +224. In particular those two heights are **6 and 4** without supplying either as a folded value. This supplies the local magnitude data used by the [30-cell 282-gap guard](https://github.com/eliottcassidy2000/math/blob/21b2dafc8fe6e33ab618a61ee18dfd10a0b3b284/research/gilbreath_282_gap_exact_local_guard_and_two_marks.md). It does not certify the rest of the shallow baseline or a later prime cluster.

## Exact raw fiber and lower bound

As in [Hardy's 248-gap residue/span coalescence](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md), replace each gap by its least positive residue to get a reference path \(r_i\). Then every lift has labels \(r_i+64k_i\) for a nondecreasing integer path \(k_i\), and the outer spans give its endpoint. There is no unused slack on the left segment, so it is unique. The right has seven steps of available slack. A suffix cumulative sum with the mod-three exclusions counts exactly **360** right lifts. Of these, 132 already coalesce with the actual row by depth 235 (in fact all by depth 41); the other **228** change at least one of the two guard marks. Applying just the two named mod-five checks leaves the stated 72. Using the full mod-three/mod-five wheel instead leaves 48, no improvement in the recovered row.

No single named mod-five exclusion can replace the two. There are two explicit hostile lifts with the same residues, order and four anchors and no multiples of 3. The first shifts slots \(23,24\) by \(+64\) and \(28,29,39,230\) by \(-64\). Its only mod-five violation is \(P_{23}=436273745\). The second shifts \(25,26,27\) by \(+64\) and \(39,230\) by \(-64\); its only mod-five violation is \(P_{27}=436273925\). Both make the two derived guard marks \((2,0)\) instead of \((6,4)\). Thus any adequate bank of named exclusions must test both slots; the code also checks singleton violation witnesses. These are synthetic increasing labels, not alternative consecutive-prime examples.

The [248-gap sparse wheel comparison](https://github.com/eliottcassidy2000/math/blob/88c026fb3ba27dee2de69a2b45db1a88e498d9/research/gilbreath_248_twelve_wheel_checks_moving_support_gluing.md) motivated separating raw reconstruction from folded reconstruction; the [wheel-and-span path rule](https://github.com/eliottcassidy2000/each-problem/blob/631fe9e9196e2626e71b609d116743bfcb899e44/gilbreath/wheel-span-and-shared-gap-height-bounds.md) motivates combining constraints on the same gap rather than using independent intervals; and the [fixed-endpoint collar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) explains why the identical contrast 2 in both guards is not a substitute for the actual heights.

~~~js
const P=436273291,lo=P-12000,hi=P+12000,z=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++){let prime=true;for(let k=2;k*k<=d;k++)if(d%k===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)z[k-lo]=1;}
const ps=[]; for(let i=lo;i<=hi;i++)if(!z[i-lo])ps.push(i);
const k=ps.indexOf(P);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function lifts(T,M,W,cap=3000){
 const n=T.length-1,r=[T[0]];for(let i=1;i<=n;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[n]-r[n])/M, C=Array.from({length:n+1},()=>new Int32Array(K+1));C[n][K]=1;
 for(let i=n-1;i>=0;i--){let s=0;for(let j=K;j>=0;j--){s=Math.min(cap+1,s+C[i+1][j]);if(W.every(p=>(r[i]+M*j)%p!==0))C[i][j]=s;}}
 const B=[];if(C[0][0]<=cap)go(1,0,[T[0]]);function go(i,v,A){if(i>n){B.push(A.slice());return;}for(let j=v;j<=K;j++)if(C[i][j]){A.push(r[i]+M*j);go(i+1,j,A);A.pop();}}
 return {n:C[0][0],K,B};
}
const left=ps.slice(k-22,k),right=ps.slice(k,k+247),whole=left.concat(right),ref=[whole];for(let d=1;d<=235;d++)ref.push(fold(ref.at(-1)));
const same=(a,b)=>a.every((v,i)=>v===b[i]);

const A=lifts(right,64,[3],1000).B;
if(lifts(left,64,[3],1000).n!==1||A.length!==360)throw Error("counts");
let kept=0,last=0,bad=0;const need=new Set();
for(const t of A){
 let x=left.concat(t),d=0;
 while(d<235&&!same(x,ref[d])){d++;x=fold(x);}
 const pass=t[23]%5!==0&&t[27]%5!==0;
 if(pass){kept++;if(!same(x,ref[d]))throw Error("bad survivor");last=Math.max(last,d);}
 if(!same(x,ref[d])){
  bad++;
  if(x[7]===6&&x[11]===4)throw Error("unexpected named marks");
  const D=t.flatMap((v,i)=>v%5===0?[i]:[]);
  if(D.length===1)need.add(D[0]);
 }
}
if(kept!==72||last!==41||bad!==228||String([...need].sort((a,b)=>a-b))!=="23,27")throw Error({kept,last,bad,need:[...need]});
console.log({kept,last,bad,need:[...need],anchors:[whole[0],left.at(-1),P,right.at(-1)],at:[right[23],right[27]]});

~~~
