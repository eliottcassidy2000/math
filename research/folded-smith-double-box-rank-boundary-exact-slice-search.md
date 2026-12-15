# Folded spectra at the double-box rank: an exact boundary search

The [sub-double classification](https://github.com/eliottcassidy2000/math/blob/a47c7e8e603f0a52e36fe79be9d53935e632fa58/research/folded-smith-crt-first-nonbox-hexagon.md) describes all reduced collisions of rank below 2r, where r=2^(d−1) is the checkerboard box rank for d pairwise coprime CRT axes. At **exactly 2r** a genuinely new shape appears: one box slice plus two hexagon slices cannot be represented by two full boxes. A short slice search gives exact width minima there, including that new possibility.

When the support width is below the CRT period P, lift the two competing exponent lists onto the same interval and remove their common entries. The signed tensor on the CRT axes has zero line sums; its effective rank is half its absolute mass. We compute exact reduced rank, and separately ambient rank at most that value, where a lower-rank collision can be padded.

## Complete slicing reduction at the boundary

If every occupied axis has only two values, the tensor is one signed box with coefficient ±2 at rank 2r. Otherwise slice on an axis with at least three occupied values. Each nonzero slice has absolute mass at least r. In one lower dimension its minimum positive-mass case is a unit box, and its next mass is at least 3r/2 in the absolute convention, with equality a six-cycle times a binary box by the earlier theorem (when the slice is one-dimensional only the unit-box and larger-mass cases apply).

There are exactly the following possibilities for a tensor of absolute mass 4r:
* Four occupied slices: all four are signed unit boxes, and their sum is zero.
* Three occupied slices, two minimal: select the two signed unit boxes; the last slice is forced to be minus their sum. Its mass is 2r, so the two boxes do not cancel at a shared entry.
* Three occupied slices, exactly one minimal: both other slices have absolute mass 3r/2, hence are signed hexagon–boxes. Choose the minimal slice and one hexagon, and force the other by the sum. The box and selected hexagon must cancel exactly r/2 entries.

This list is exhaustive by adding the mass lower bounds; it is a slice classification and not a claim of unique factorizations within each case. In the last case there are two nonminimal slices but three occupied values on the slicing axis. A sum of two full boxes has four slice incidences in total, and can therefore have *at most one* nonminimal slice on an axis with three occupied values. Thus the last case is genuinely outside the previous two-box dictionary. Its signed overlap is not detectable just by counting axes.

## Exact width minima

| Axes | Ambient rank ≤2r | Exactly reduced rank 2r | A sharp shape at exact rank |
|---|---:|---:|---|
| 2, 3, 5 | 22 | 23 | doubled box |
| 2, 5, 7 | 47 | 47 | doubled box |
| 3, 4, 5 | 36 | 41 | one box and two hexagons |
| 3, 5, 7 | 64 | 70 | one box and two hexagons |
| 2, 3, 5, 7 | 169 | 175 | one box and two hexagons |
| 2, 3, 5, 11 | 257 | 261 | one box and two hexagons |
| 3, 4, 5, 7 | 312 | 315 | four box slices |

In particular at rank 16 the exact widths are **175**, **261**, and **315** for the three four-axis banks in the table, respectively. This does *not* improve the already attainable lower-rank widths 169, 257 and 312 in those banks. The distinction is that the first two strict rank-16 witnesses require the new box-and-two-hexagons slice type.

For the search, normalize the interval to [0,W] by translation; CRT folding is invariant under a common exponent translation. Generate all signed box/hexagon slices in the remaining axes, keeping a candidate only where its support is allowed by the anchored width. A signed sum of two slices is represented by two support masks and two masks for multiplicity two, so cancellation, its mass, and the support of the forced third slice are exact. Four minimal slices are handled by matching the signed sum of the first pair with the negative sum of the last pair, retaining the slice labels. Binary search in W gives the minimum. The replay verifies every returned witness by folding its two lists separately at every packet. Equal determinant is **not** imposed in these figures.

```js
function audit() {
function plan(m,strict){
 const d=m.length,P=m.reduce((a,b)=>a*b),J=m.map(x=>P/x),mu=1<<(d-1),bits=n=>1n<<BigInt(n);
 const sub=(n,k)=>{let out=[];function go(x,a){if(a.length===k){out.push(a);return;}for(let y=x;y<n;y++)go(y+1,[...a,y]);}go(0,[]);return out;};
 const cart=(sets,f,i=0,a=[])=>{if(i===sets.length){f(a);return;}for(let x of sets[i])cart(sets,f,i+1,[...a,x]);};
 const pcs=(p,n)=>[p,n,p|n];
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 const sum=(A,B,s)=>{let p=B[s?1:0],n=B[s?0:1],c=(A[0]&n)|(A[1]&p);return [(A[0]|p)&~c,(A[1]|n)&~c,A[0]&p,A[1]&n,pop(c)];};
 const sig=(a,s)=>[a[s?1:0],a[s?0:1],a[s?3:2],a[s?2:3]].map(t=>t.toString(16)).join(':');
 const axes=[];
 for(let axis=0;axis<d;axis++){
  const rest=m.map((x,i)=>i).filter(i=>i!==axis),size=P/m[axis];
  const index=a=>a.reduce((n,x,j)=>n*m[rest[j]]+x,0);
  const B=[],H=[],res=[];
  cart(rest.map(i=>Array.from({length:m[i]},(_,j)=>j)),a=>res.push(a.reduce((n,x,j)=>n+x*J[rest[j]],0)%P));
  const choose=(extra)=>{let pool=extra?H:B;
   cart(rest.map((i,j)=>sub(m[i],extra?.includes(j)?3:2)),sets=>{
    const get=(perm)=>{let p=0n,n=0n;
     cart(sets,a=>{let ix=sets.map((s,j)=>s.indexOf(a[j])),v=ix.reduce((x,y,j)=>x+(extra?.includes(j)?0:y),0);
      if(extra){let [i,j]=extra;if(ix[j]===perm[ix[i]])return;v+=+(ix[j]===perm[(ix[i]+1)%3]);}
      if(v%2)n|=bits(index(a));else p|=bits(index(a));
     });pool.push(pcs(p,n));};
    if(extra){for(const x of [0,1,2])for(const y of [0,1,2])if(x!==y)get([x,y,3-x-y]);}else get(null)
   });
  };choose(null);for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++)if(m[rest[i]]>=3&&m[rest[j]]>=3)choose([i,j]);
  axes.push({axis,B,H,res});
 }
 function check(W){
  for(let {axis,B,H,res} of axes){
   const q=m[axis],Z=Array(q).fill(0n);for(let i=0;i<q;i++)for(let j=0;j<res.length;j++)if((i*J[axis]+res[j])%P<=W)Z[i]|=bits(j);
   let A=Z.map(z=>B.filter(v=>(v[2]&~z)===0n)),E=Z.map(z=>H.filter(v=>(v[2]&~z)===0n));
   const output=(why,lists)=>{
    let p=[],n=[];for(let [lab,X,sign] of lists)for(let i=0;i<res.length;i++){
     let a=(X[0]&bits(i)?1:0)+(X.length>=4&&(X[2]&bits(i))?1:0),b=(X[1]&bits(i)?1:0)+(X.length>=4&&(X[3]&bits(i))?1:0);
     while(a--) (sign?n:p).push((lab*J[axis]+res[i])%P);
     while(b--) (sign?p:n).push((lab*J[axis]+res[i])%P);
    }return {why,axis,p:p.sort((a,b)=>a-b),n:n.sort((a,b)=>a-b)};
   };
   for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)for(let X of A[a])if((X[2]&~Z[b])===0n)return output('box',strict?[[a,X,0],[b,X,1],[a,X,0],[b,X,1]]:[[a,X,0],[b,X,1]]);
   for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(a!==b)
    for(let X of A[a])for(let Y of (a<b?A[b].concat(E[b]):E[b])){
     let isH=pop(Y[2])>mu;
     for(let s of [0,1]){let V=sum(X,Y,s);if(isH&&2*V[4]<mu)continue;if(strict&&(isH?2*V[4]!==mu:V[4]!==0))continue;
      const occ=V[0]|V[1];for(let c=0;c<q;c++)if(c!==a&&c!==b&&(occ&~Z[c])===0n)return output(isH?'one box and two hexagons':'two box slices',[[a,X,0],[b,Y,s],[c,V,1]]);
     }
    }
   for(let a=0;a<q;a++)for(let b=a+1;b<q;b++){
    if(b>=q-2)continue;let M=new Map();
    for(let X of A[a])for(let Y of A[b])for(let s of [0,1])M.set(sig(sum(X,Y,s),0),[X,Y,s]);
    for(let c=b+1;c<q;c++)for(let e=c+1;e<q;e++)for(let X of A[c])for(let Y of A[e])for(let s of [0,1]){
     let V=sum(X,Y,s);
     for(let g of [0,1]){let hit=M.get(sig(V,1-g));if(hit)return output('four box slices',[[a,hit[0],0],[b,hit[1],hit[2]],[c,X,g],[e,Y,s^g]]);}
    }
   }
  }return null;
 }
 let l=0,h=P-1;while(h-l>1){let w=(h+l)>>1;if(check(w))h=w;else l=w}
 let x=check(h);if(!x||x.p.length!==x.n.length||(strict?x.p.length!==2*mu:x.p.length>2*mu))throw Error(JSON.stringify(x));
 for(let a of m){const D=P/a,c=new Map();for(let e of x.p)c.set(e%D,(c.get(e%D)||0)+1);for(let e of x.n)c.set(e%D,(c.get(e%D)||0)-1);if([...c.values()].some(t=>t))throw Error("marginal");}
 return [m,h,x];
}
return [[2,3,5],[2,5,7],[3,4,5],[3,5,7],[2,3,5,7],[2,3,5,11],[3,4,5,7]].map(m=>[plan(m,false),plan(m,true)]);
}
console.log(audit().map(([a,b])=>[a[0],a[1],b[1],b[2]]));
```

Three archive draws: the [signed Petersen–Golay hexads](https://github.com/eliottcassidy2000/math/commit/db4939c4e7270d921ae6c16264453e17d607bdf6) use common support plus distinct signs to separate overlaps; the [square-root reset's tied trades](https://github.com/eliottcassidy2000/math/commit/a7add9a37113ecb9532a5d1d1fa8105968a358ef) motivate keeping paired partial sums rather than endpoint totals; the [remote triangle batch](https://github.com/eliottcassidy2000/math/commit/2428948b41c13bf572a1641b7934eda7756ce418) is a separate example where two individually admissible moves do not determine the behavior of their combined support. This classifies a fold observer, not the actual Project 11 quotient or its geometric height.
