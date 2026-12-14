# Shortest physical spans through eleven, and the extra price of the prime wheel

The [depth-five separation of peak and physical half-span](https://github.com/eliottcassidy2000/math/blob/c04be256f09f77838a69e17cbee8661a58690379/research/heraclitus_gilbreath_complete_codebook_peak_vs_total_half_gap_20261214.md) extends beyond a single exception. For a positive integer right half-gap tape that exposes every strict left-edge sign word, the exact minimum physical half-spans are
\[
\begin{array}{c|rrrrrrr}
d&5&6&7&8&9&10&11\\ \hline
\min\sum a_i&61&120&237&486&967&1960&3913.
\end{array}
\]
There is a unique minimizer at each depth through nine and exactly two at each of depths ten and eleven. The depth-eleven pair is
\[
 (2177,1025,385,1,1,193,33,17,73,5,3),\quad
 (2177,1025,385,1,1,193,33,81,9,5,3).
\]
Both have the same driver \((2177,1152,512,256,128,64,32,16,8,4,2)\). This shows exact physical-span ties even after the codebook driver itself is pinned.

At depths five and six, imposing local prime feasibility on **each** branch changes the minimum to **93 and 189**, versus 61 and 120. At depth five the only optimal tails are \((48,24,12,6,3)\) and \((50,25,12,5,1)\); at six only \((96,48,24,12,6,3)\). Here each branch may choose a different positive left seed, with no common residue constraint, but every branch's full offset packet must separately be admissible at every prime. This is only a local necessary condition for realizing all words on consecutive primes.

## Prefix certificate for the unconstrained optimum

Put \(b_j=(D^j a)_0\). The full-codebook criterion is \(b_j\ge2+\sum_{k>j}b_k\); thus any still-unseen tail of length \(d-j-1\) has sum at least \(U=2^{d-j}-2\). Fix a top prefix. Its most recent right diagonal is \(c\). Adding a top value \(x\) produces a new left driver \(F(x)=f_{c_{j-1}}\circ\cdots\circ f_{c_0}(x)\), where \(f_b(x)=|x-b|\). Previous inequalities now restrict \(F(x)\) to the interval
\[
 2+U\le F(x)\le \min_{i<j}\left[b_i-2-U-\sum_{i<k<j}b_k\right].
\]
The current best span bounds \(x\), leaving one unit per unfilled top position. To generate precisely the possible \(x\), propagate its entire integer interval forward, then pull back the desired output interval across the folds. The inverse of \([l,h]\) at driver \(c_i\) is \([c_i-h,c_i-l]\cup[c_i+l,c_i+h]\); intersect with the forward interval after each step. Merging adjacent intervals loses no integer. Every pruning inequality is necessary, and at a leaf the prefix tests are the original driver tests. A descending dyadic tail gives the initial upper bound. A separate forward-only replay reproduced the minima through depth ten.

## Wheel certificate with separately chosen seeds

When the right tail is fixed, its suffix offsets (in half-gap units) are the partial sums including zero. For each odd prime \(p\le d+2\), covering all classes rejects the entire tail. If precisely one class \(h\) is missing, the initial extra seed \(x\) blocks the missing class precisely when \(x\equiv-h\bmod p\). If more than one is missing, no single extra seed can block the packet. Odd prime offsets use twice these positions, which does not change coverage. The prime 2 never obstructs the even offsets.

For the strict driver inequalities the comparison thresholds are generated backwards by placing the next threshold list and its reflection around the current driver, with the current driver itself between them. Check that each open chamber interval contains an integer not in any forbidden seed class. The last unbounded interval always can, by CRT. Larger primes cannot be covered by \(d+2\) points. In the prefix search, any suffix partial-sum set already covering a prime is pruned immediately. Using the displayed feasible tails as upper bounds, this proves the depth-five and depth-six wheel minima exactly; it also explains why just checking the suffix is too weak.

The atlas's fixed-driver interval transport supplies the backward preimages; the marked-span fiber motivates optimizing the top span instead of the driver sum; and the sparse merge card cautions that a complete interval and a list of retained witnesses impose different costs. No statement about the actual prime wall follows.

~~~js
function fastSpan(d){
 let best=2**(d+1)-2,all=[],visited=0,accepted=0;
 const a=[],b=[];
 function preimages(row,l,h,u,v){
  const lo=[l],hi=[h];
  for(let j=0;j<row.length;j++){const c=row[j],A=lo[j],B=hi[j];lo.push(c<A?A-c:c>B?c-B:0);hi.push(Math.max(Math.abs(A-c),Math.abs(B-c)));}
  let ranges=[[Math.max(u,lo.at(-1)),Math.min(v,hi.at(-1))]].filter(([a,b])=>a<=b);
  for(let j=row.length-1;j>=0&&ranges.length;j--){
   const c=row[j],A=lo[j],B=hi[j],next=[];for(const [s,t] of ranges){
    let l=Math.max(A,c-t),h=Math.min(B,c-s);if(l<=h)next.push([l,h]);
    l=Math.max(A,c+s);h=Math.min(B,c+t);if(l<=h)next.push([l,h]);}
   next.sort((p,q)=>p[0]-q[0]);ranges=[];for(const [l,h] of next){const last=ranges.at(-1);if(last&&l<=last[1]+1)last[1]=Math.max(h,last[1]);else ranges.push([l,h]);}
  }
  return ranges;
 }
 function go(j,used,row){
  if(j===d){if(used<best){best=used;all=[];}if(used===best)all.push({a:[...a],b:[...b]});return;}
  const tailMin=2**(d-j)-2,u=tailMin+2;let v=Infinity,T=tailMin;
  for(let i=j-1;i>=0;i--){v=Math.min(v,b[i]-T-2);T+=b[i];}
  const h=best-used-(d-j-1);if(h<1||u>v)return;
  for(const [l,h0] of preimages(row,1,h,u,v))for(let x=l;x<=h0&&x<=best-used-(d-j-1);x++){
   visited++;const z=[x];for(let i=0;i<j;i++)z.push(Math.abs(z[i]-row[i]));
   if(z[j]<u||z[j]>v)throw Error("preimage");
   accepted++;a.push(x);b.push(z[j]);go(j+1,used+x,z);a.pop();b.pop();
  }
 }
 go(0,0,[]);return {d,best,all,visited,accepted};
}
function fullSpan(d,cap){
 let best=cap,all=[],visited=0,accepted=0;
 const a=[],b=[]; const ps=[3,5,7,11,13,17].filter(p=>p<=d+2), masks=ps.map(()=>1);
 function preimages(row,l,h,u,v){
  const lo=[l],hi=[h];
  for(let j=0;j<row.length;j++){const c=row[j],A=lo[j],B=hi[j];lo.push(c<A?A-c:c>B?c-B:0);hi.push(Math.max(Math.abs(A-c),Math.abs(B-c)));}
  let ranges=[[Math.max(u,lo.at(-1)),Math.min(v,hi.at(-1))]].filter(([a,b])=>a<=b);
  for(let j=row.length-1;j>=0&&ranges.length;j--){
   const c=row[j],A=lo[j],B=hi[j],next=[];for(const [s,t] of ranges){
    let l=Math.max(A,c-t),h=Math.min(B,c-s);if(l<=h)next.push([l,h]);
    l=Math.max(A,c+s);h=Math.min(B,c+t);if(l<=h)next.push([l,h]);}
   next.sort((p,q)=>p[0]-q[0]);ranges=[];for(const [l,h] of next){const last=ranges.at(-1);if(last&&l<=last[1]+1)last[1]=Math.max(h,last[1]);else ranges.push([l,h]);}
  }
  return ranges;
 }
 function wheel(b){
 const rules=[];
 for(let k=0;k<ps.length;k++){const p=ps[k],m=masks[k],holes=[];for(let j=0;j<p;j++)if(!(m>>j&1))holes.push(j);
 if(!holes.length)return false;if(holes.length===1)rules.push([p,(p-holes[0])%p]);}
 let th=[];for(let j=b.length-1;j>=0;j--)th=[...th.map(x=>b[j]-x).reverse(),b[j],...th.map(x=>b[j]+x)];
 let lo=1;for(const t of th){let x=lo;while(x<t&&rules.some(([p,h])=>x%p===h))x++;if(x>=t)return false;lo=t+1;}return true;
 }
 function go(j,used,row){
  if(j===d){if(!wheel(b))return;if(used<best){best=used;all=[];}if(used===best)all.push({a:[...a],b:[...b]});return;}
  const tailMin=2**(d-j)-2,u=tailMin+2;let v=Infinity,T=tailMin;
  for(let i=j-1;i>=0;i--){v=Math.min(v,b[i]-T-2);T+=b[i];}
  const h=best-used-(d-j-1);if(h<1||u>v)return;
  for(const [l,h0] of preimages(row,1,h,u,v))for(let x=l;x<=h0&&x<=best-used-(d-j-1);x++){
   visited++;const old=masks.slice();let admissible=true;for(let k=0;k<ps.length;k++){masks[k]|=1<<((used+x)%ps[k]);if(masks[k]===2**ps[k]-1)admissible=false;}if(!admissible){for(let k=0;k<ps.length;k++)masks[k]=old[k];continue;}const z=[x];for(let i=0;i<j;i++)z.push(Math.abs(z[i]-row[i]));
   if(z[j]<u||z[j]>v)throw Error("preimage");
   accepted++;a.push(x);b.push(z[j]);go(j+1,used+x,z);a.pop();b.pop();for(let k=0;k<ps.length;k++)masks[k]=old[k];
  }
 }
 go(0,0,[]);return {d,best,all,visited,accepted};
}
for(let d=5;d<=11;d++)console.log(fastSpan(d));
console.log(fullSpan(5,93),fullSpan(6,189));
~~~
