# The first possible signed row motif is a common-cut test

In the row-ordered antipodal model, use an arbitrary order on the rows \(\{\pm1,\ldots,\pm d\}\), \(d\ge2\). Column words \(x\in\{\pm1\}^d\) have multiplicities \(h+q\prod_i x_i\), where \(0<|q|\le h\); row \(s\,i\) reads \(s x_i\). A motif keeps the row order and the two sorts of vertices, and forgets row names and internal column arcs. [Heraclitus](https://github.com/eliottcassidy2000/math/commit/58a58b32dcedfe7412b024ed673270fb4261f3d1) proved a universal lower bound \(d+2\), achieved by a particular separated order, and a delay to \(2d+1\) with consecutive pairs. **Exactly the row orders admitting a cut between the two ends of every pair attain the lower bound.** Equivalently the first \(d\) rows must use all \(d\) axes. When they do, the maximum signed gap at order \(d+2\) is \(2^d|q|\), attained by an alternating word. This is an intermediate marked deck, not a theorem about arbitrary unmarked tournament completions.

### Exact one-column calculation

Let \(z_+,z_-\) be noncommuting letters, \(A=(z_++z_-)/2\), \(B=(z_+-z_-)/2\). Multiply the row factors \(1+A+s x_i B\) in the prescribed order. The coefficient of a word counts row subsequences read by column \(x\). The difference of the \(q\) and \(-q\) populations equals \(2q\,2^d\) times the full parity coefficient, working in \(x_i^2=1\).

Every axis must contribute a \(B\), and only one of its two rows can do so: exactly one \(B\) per axis. At degree \(d\) there is no \(A\); all \(B\)'s commute with one another, and the opposite row signs cancel. At degree \(d+1\), fix the row supplying the single \(A\). If the two endpoints of another axis are on the same side of that row, its two \(B\)-choices yield the same word and cancel. Therefore the \(A\) row must be either the last opening endpoint or first closing endpoint of a common cut. If no cut exists, there is no surviving contribution.

With a common cut, write \(P\) for the product of the signs of the opening endpoints, and \(u\) for the number-of-\(B\)'s-to-the-left marker. For the last opening row (which supplies \(A\)), the mate is on the right and has the opposite sign; the other axes give the product of left-minus-right choices. This contribution is \(-P(u-1)^{d-1}\). For the first closing row the mate is on the left and gives \(Pu(u-1)^{d-1}\). Their sum is \(P(u-1)^d\), including when the two distinguished rows are mates. Hence for a word \(y=(y_0,\ldots,y_d)\) of signs, the signed gap is
\[
 qP\left(\prod_{j=0}^d y_j\right)
           \sum_{k=0}^d(-1)^{d-k}\binom dk y_k.
\]
Each of the \(d+1\) letters contributes a factor \(1/2\), explaining the prefactor \(q\). The triangle bound gives \(2^d|q|\), and matching the alternating binomial signs attains it.

### Two or more columns at the threshold

A row selection missing any axis has identical projected column populations for \(q\) and \(-q\), including counts of distinct columns with prescribed words. At order at most \(d+2\), two columns with all axes covered therefore require exactly \(d\) rows, one from each axis. If \(S\) is the product of the selected row signs, the number of columns reading a fixed displayed word \(y\) is \(h+qS\prod y\). Counts of distinct column pairs use only these multiplicities and the equality of the two displayed words, not the row identities. The \(2^d\) choices of the rows split equally by \(S=\pm1\), so averaging cancels every contrast. Three columns leave too few rows. This proves necessity for the entire marked deck at order \(d+2\).

### Longer one-column motifs

At degree \(d+k\), fix the \(k\) distinct rows supplying the \(A\)'s. The same gap cancellation shows that these positions must hit every closed pair interval: for an axis not supplying an \(A\) at an endpoint, there must be an \(A\) strictly between the two \(B\)-choices. In particular \(k\) is at least the largest number of pair intervals with disjoint sets of positions. This only bounds one-column motifs. For any concatenation of \(b\) disjoint row blocks each with its own common cut, the first one-column degree is exactly \(d+b\): the parity coefficient factors as an ordered product of local parity coefficients on disjoint axis sets, and the first nonzero homogeneous terms have nonzero product in the free associative algebra over \(\mathbb Q\). This recovers consecutive pairs at the one-column level and permits intermediate delays.

Three independent cues: [a labeled reflection seam](https://github.com/eliottcassidy2000/math/commit/d2e2a2f14ae41115945773a7f2640fe4464bf7e4) suggests checking whether a single cut can meet all local involutions; [a prime-cylinder feedback seam](https://github.com/eliottcassidy2000/math/commit/ef24e34dcb4dfab7bf0addfbc0c9ad3706b74c9c) suggests freezing the exceptional factors before summation; [March's cut/cycle split](https://github.com/eliottcassidy2000/math/commit/2afd66bf44426946de827bdab26d75d044eb105c) suggests separating displayed orientation signs from changes of row frame. The [concurrent XOR-circuit motif result](https://github.com/eliottcassidy2000/math/commit/9307ce023600364d3e394df316e7c5680717b84c) treats relative signs of multiple modes; ours concerns one parity mode and retained row order.

### Replay

Every pairing of the row positions for \(d=2,3,4,5\), with two sign assignments each, is checked against direct occurrence counts for every word. The code also computes the more redundant signed three-chamber formula grouped by the doubled axis. It verifies 2,136 boards and 128,208 words.

```js
function divergence(w) {
  const d=w.length/2, D=Array(d+1).fill(0), H=Array.from({length:d+1},()=>Array(d+1).fill(0));
  const ends=Array.from({length:d},()=>[]);
  w.forEach((v,t)=>ends[Math.abs(v)-1].push([t,Math.sign(v)]));
  for(const [[l,s],[r]] of ends) {
    const chamber=t=>t<l?0:t<r?1:2;
    let M=new Map([[0,s]]);
    for(const [[u,a],[v,b]] of ends) if(u!==l) {
      let N=new Map();
      for(const [k,z] of M) for(const [t,sign] of [[u,a],[v,b]]) {
        const c=chamber(t), key=k+(c===0?d+1:c===1?1:0);
        N.set(key,(N.get(key)||0)+sign*z);
      }
      M=N;
    }
    for(const [k,z] of M) {
      const i=Math.floor(k/(d+1)), j=i+1+k%(d+1);
      H[i][j]+=z; D[i]+=z; D[j]-=z;
    }
  }
  return {D,H};
}
function brute(w) {
 const d=w.length/2, C=Array(2**(d+1)).fill(0);
 for(let x=0;x<2**d;x++) {
  const sense=w.map(v=>(x>>(Math.abs(v)-1)&1)===Number(v<0)?1:-1);
  const parity=Array.from({length:d},(_,j)=>x>>j&1?-1:1).reduce((a,b)=>a*b,1);
  function walk(i,k,word) {
   if(!k){C[word]+=2*parity;return;}
   for(let j=i;j<=2*d-k;j++)walk(j+1,k-1,(word<<1)|Number(sense[j]<0));
  }
  walk(0,d+1,0);
 }
 return C;
}
function* pairings(a) {
 if(!a.length){yield [];return;}
 for(let j=1;j<a.length;j++)for(const q of pairings(a.slice(1,j).concat(a.slice(j+1))))yield [[a[0],a[j]],...q];
}
const normDummy=D=>D.reduce((a,b)=>a+Math.abs(b),0);
let boards=0,words=0,truly=0,stats=[],ex=[];
for(let d=2;d<=5;d++) {
 let nonzero=0,withCut=0,hh=0,total=0,max=0;
 for(const p of pairings(Array.from({length:2*d},(_,i)=>i))) {
  const w=Array(2*d);
  p.forEach(([x,y],i)=>{w[x]=i+1;w[y]=-i-1;});
  const {D,H}=divergence(w), found=D.some(Boolean), cut=Math.max(...p.map(q=>q[0]))<Math.min(...p.map(q=>q[1]));
  total++; nonzero+=found; withCut+=cut;
  if(found!==cut)throw Error('common-cut characterization');
  if(found && normDummy(D)!==2**d)throw Error('incorrect maximum');
  if(!found && H.some(r=>r.some(Boolean))) hh++;
  if(!cut && found && ex.length<2)ex.push([w,D]);
  const norm=D.reduce((a,b)=>a+Math.abs(b),0);max=Math.max(max,norm);
  for(const t of [w,w.map(v=>Math.abs(v)%2?-v:v)]) {
   const D=divergence(t).D,C=brute(t);boards++;
   for(let m=0;m<C.length;m++){
    const y=D.map((_,i)=>m>>(d-i)&1?-1:1);
    const expected=-y.reduce((a,b)=>a*b,1)*y.reduce((a,b,i)=>a+D[i]*b,0);
    const cutFormula=Array.from({length:d+1},(_,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(d+1-i)/i;return z*(-1)**(d-k)*y[k];}).reduce((a,b)=>a+b,0) * y.reduce((a,b)=>a*b,1) * p.reduce((a,[j])=>a*Math.sign(t[j]),1);
    if(C[m]!== (cut?cutFormula:0))throw Error('closed formula');
    if(C[m]!==expected)throw Error([t,m,C[m],expected]);words++;
   }
  }
 }
 stats.push([d,total,nonzero,withCut,hh,max]);
}
console.log({boards,words,stats,ex});
```
