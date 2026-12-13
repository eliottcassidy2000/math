# Two fewer parity reads cost exactly four extra sites

**Proved in the free-mask, free-functional model.** For residual ternary dimension d>=4 and d−2 binary parity reads of ternary support bits, the least number of distinct sites is **d+4**. This is the next diagonal after [d−1 reads and d+2 sites](https://github.com/eliottcassidy2000/abstract-structures/commit/bade23d89b7f1c9c79d10adc5525ba9940c32d68). No matching circular-window layout is asserted.

For sufficiency use two independent dimension-two blocks, reading the parity of the four projective directions in each, and add d−4 singleton tests. This uses d−2 parity bits and d+4 sites. In particular rank four with two parity bits needs eight sites, not the fourteen from singleton peeling followed by a rank-three projective read.

## Collapse every possible repeated site to a projective support

The ternary evaluation must be injective. Write its image as ker A in F3^n, with s=n−d check rows in A, and let K be the binary kernel of the parity reads. Then dim K>=s+2.

Group the nonzero columns of A by projective direction in F3^s. Project a binary support to the parity of its size in each group, ignoring zero columns. Call a projected subset zero-summable if one can give its chosen representatives signs ±1 with signed sum zero. The empty set counts as zero-summable.

If the projection of a nonzero b in K is zero-summable, then b actually occurs as a support in ker A. Choose one site from every odd group and give it the representative sign, corrected for the column's own sign. The remaining sites cancel in pairs within each group. Zero columns impose no condition. Therefore successful repair projects K **injectively** to a binary subspace that avoids every nonzero zero-summable projective subset. This is a reduction for arbitrary repeated and zero columns, not just codes with distinct chosen sites.

At s=0 or s=1 there are too few projective coordinates for dim K>=s+2. At s=2 there are four projective directions, so dimension four would fill the space, including a signed zero-summable triple. At s=3 the largest avoiding subspace in the 13-point ternary projective plane has dimension four, by the finite certificate below. Thus no n<=d+3 bank works.

## The projective-plane certificate

For each subset compute the set of ternary vector sums from choosing signs. Remove the lowest bit and union the two translates of its smaller sum set. Of 8191 nonempty subsets exactly 1703 avoid zero; their counts at sizes 1 through 7 are 13,78,234,481,585,234,78, with no larger ones.

Build a candidate binary subspace by adjoining the least representative of a new coset (in integer mask order), requiring every member of that coset to be allowed. Keep only the minimum representative of each future coset, greater than the previous choice. Any target extension can be followed by choosing its least member outside the current span, so this is exhaustive. If the number of remaining representatives is below the number of nontrivial cosets needed to reach dimension five, prune. The replay inspects 8,428 nodes and finds no dimension-five subspace; it finds the dimension-four generators (1,18,66,258) in the stated projective order. An independent enumeration of 2,380 ternary check-column multisets up to a chosen basis for d=4,n=7 also found no repair.

```js
function projBound(s,k){
 const tri=3**s,dirs=[];
 for(let x=1;x<tri;x++){let y=x;while(y%3===0)y=Math.floor(y/3);if(y%3===1)dirs.push(x);}
 const n=dirs.length, N=1<<n, A=Array.from({length:tri},(_,a)=>Array.from({length:tri},(_,b)=>{let z=0,d=1,x=a,y=b;for(let i=0;i<s;i++){z+=((x%3+y%3)%3)*d;x=Math.floor(x/3);y=Math.floor(y/3);d*=3;}return z;})),neg=Array.from({length:tri},(_,a)=>A[a][a]);
 const U=new Uint32Array(N);U[0]=1;const good=new Uint8Array(N),H=new Int32Array(n+1);let choices=[];
 for(let S=1;S<N;S++){
  const e=S&-S,a=dirs[31-Math.clz32(e)],b=neg[a];let t=U[S^e],m=0;
  while(t){const bit=t&-t,v=31-Math.clz32(bit);m|=(1<<A[v][a])|(1<<A[v][b]);t^=bit;}
  U[S]=m;if(!(m&1)){good[S]=1;choices.push(S);let j=0,u=S;while(u){u&=u-1;j++;}H[j]++;}
 }
 let hit=null,best=[],nodes=0;
 // Increasing minimal nonzero coset representatives avoid revisiting a basis ordering.
 function rec(sub,C,seq) {
  if(seq.length>best.length)best=seq;
  if(seq.length===k){hit=seq;return;}
  if(C.length<(1<<(k-seq.length))-1)return;
  nodes++;
  for(let j=0;j<C.length;j++){
   const v=C[j], L=sub.map(x=>x^v);
   if(L.some(x=>!good[x]||x<v))continue;
   const ext=sub.concat(L);
   const later=[];for(let i=j+1;i<C.length;i++){
    const w=C[i];
    if(ext.every(x=>good[x^w]&&(x^w)>=w))later.push(w);
   }
   // later stores minimum coset representatives, one per future coset.
   if(later.length>=(1<<(k-seq.length-1))-1)rec(ext,later,[...seq,v]);if(hit)return;
  }
 }
 rec([0],choices,[]);return {s,k,n,allowed:choices.length,H:[...H],nodes,hit,best,dirs};
}
const q=projBound(3,5),w=projBound(3,4);
if(q.allowed!==1703||q.H.join()!=="0,13,78,234,481,585,234,78,0,0,0,0,0,0"||
  q.nodes!==8428||q.hit!==null||String(w.hit)!=="1,18,66,258")throw Error("projective rank");
```

This is a finite reconstruction result, distinct from the [near-full circular-layout classification](https://github.com/eliottcassidy2000/math/commit/c8671a73602bc831fd0cd85e574eddb90aa964a7) and from prime occurrence.
