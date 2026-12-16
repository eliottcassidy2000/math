# A different 3617 minimum needs at least 22 new steps

**Finite exact exclusion.** Keep the equal-ratio width-eight prefix at prime 3617. A different (overlapping) minimum with 451 full arms must replace at least **22** reference steps. If the invaders occupy exactly three step cosets it needs at least **41** replacements, and if exactly four it needs at least **35**. These are necessary bounds, not new covers or a proof of full uniqueness.

This builds on the [one-coset and clean-lane normalization](https://github.com/eliottcassidy2000/math/blob/da8e88da3e3741f7fc132954a511b5071cda776d/research/gilbreath-3617-minimum-overlap-needs-two-new-step-cosets.md) and [two-coset veto](https://github.com/eliottcassidy2000/math/blob/22c0b02f2183437ed5c11e066998998933a7f926/research/gilbreath-3617-overlapping-minimum-needs-three-invading-cosets.md). Work after restoring the prefix-only tile. In each of the three clean output cosets 0,4,5 all 452 residues must be covered exactly once. Let R be the deleted reference coordinates in Z/452. Move all invading steps by their output shift in color 0. Their shifted coordinates are now a partition of R by invading color i.

In output color 4, each point u in R of color i moves to u+a_i. In output color 5 it moves to u+b_i. **Both maps must be permutations of R.** Here a_i,b_i are the differences of the named shifts from color 0; the source table comes directly from the normalized logs modulo 3616. Summing both permutations shows that the vector c of invading color counts must satisfy
```
Σ c_i a_i ≡ Σ c_i b_i ≡ 0 mod 452.
```
This residue-return condition needs no model of the dirty lanes. The exact count search from size 1 through 21 leaves only sizes 15 and 21. Colors 2 and 4 have the same two shifts and can be merged for the clean tests. After merging them, the sole count vector at 15 is (0,1,3,0,4,6,1); at 21 it is (5,4,1,0,10,1,0).

* At **15**, no proper nonempty submultiset of the color counts has zero b-shift. Therefore the color-5 permutation must be one 15-cycle. Start it at the unique point of color 7 and translate that point to zero. The sequence of colors determines every point of the cycle by partial sums of b. None of the sequences lets the color-4 shifts permute the same points.
* At **21**, the only proper zero a-shift submultisets are the singleton of color 6 and its complement. Since a₆=0 the singleton is fixed, and the remaining twenty points are one color-4 cycle. Start at the unique point of color 3 and translate it to zero. The color-5 images of these twenty points must leave the set at exactly one point, which identifies the color-6 singleton's address. Its b-shift must land at the sole unfilled location of the twenty-cycle. Checking the 126,126 color orders that survive image-injectivity pruning gives none.

The support-specific lower bounds use only the two moment conditions. Translate by one allowed color vector on the 452×452 residue torus; the shortest positive return to zero gives a lower bound on the number of shifts. Exact breadth-first checks across all three-color and four-color subsets give 41 and 35 respectively. The return search is a relaxation (each allowed color need not actually appear); no attainment of 41 or 35 is claimed.

```js
const N=452;
const D=[[0,0,0],[257,450,196],[7,450,194],[261,448,194],[5,448,192],[3,253,192],[3,3,449],[1,257,199]];
const a=D.slice(1).map(([x,y])=>(y-x+N)%N);
const b=D.slice(1).map(([x,y,z])=>(z-x+N)%N);
function census(n) {
 const W=[];
 function go(i,left,u,v,c) {
  if(i===6){if((u+left*a[i])%N===0&&(v+left*b[i])%N===0)W.push(c.concat(left));return;}
  for(let j=0;j<=left;j++)go(i+1,left-j,u+j*a[i],v+j*b[i],c.concat(j));
 }
 go(0,n,0,0,[]);return W;
}
for(let n=1;n<=21;n++){
 const W=census(n);if(W.length!==(n===15?2:n===21?5:0))throw Error('count '+n);
 for(const c of W)if(n===15?String([c[0],c[1]+c[3],c[2],c[4],c[5],c[6]])!=='0,1,3,4,6,1':
                     String([c[0],c[1]+c[3],c[2],c[4],c[5],c[6]])!=='5,4,1,10,1,0')throw Error(c);
}
function proper(C,d) {
 const R=[];
 function go(i,s,k,w){if(i===7){if(k>0&&k<C.reduce((x,y)=>x+y,0)&&s%N===0)R.push(w);return;}
  for(let j=0;j<=C[i];j++)go(i+1,s+j*d[i],k+j,w.concat(j));}
 go(0,0,0,[]);return R;
}
if(proper([0,1,3,0,4,6,1],b).length)throw Error('15 decomposes');
if(JSON.stringify(proper([5,4,1,0,10,1,0],a))!=='[[0,0,0,0,0,1,0],[5,4,1,0,10,0,0]]')throw Error('21 decomposes');
function traverse(C,anchor,first,second,fixed) {
 let n=0,hits=0;const need=C.reduce((x,y)=>x+y,0),U=[anchor],X=[0];
 const inside=new Uint8Array(N),used=new Uint8Array(N);inside[0]=1;used[second[anchor]]=1;
 C=C.slice();C[anchor]--;
 function go(x){
  if(X.length===need){
   if(x)throw Error('not closed');
   n++;
   const out=X.map((y,j)=>(y+second[U[j]])%N).filter(y=>!inside[y]);
   if(fixed===null?out.length===0:
       out.length===1&&inside[(out[0]+second[fixed])%N]&&!used[(out[0]+second[fixed])%N])hits++;
   return;
  }
  if(inside[x])throw Error('unexpected shorter cycle');
  inside[x]=1;X.push(x);
  for(let i=0;i<7;i++)if(C[i]){
   const y=(x+second[i])%N;if(used[y])continue;
   used[y]=1;C[i]--;U.push(i);go((x+first[i])%N);U.pop();C[i]++;used[y]=0;
  }
  X.pop();inside[x]=0;
 }
 go(first[anchor]);return [n,hits];
}
if(traverse([0,1,3,0,4,6,1],6,b,a,null)[1])throw Error('15 survives');
if(String(traverse([5,4,1,0,10,0,0],2,a,b,5))!=='126126,0')throw Error('21 survives');
function shortest(I){
 const V=new Int16Array(N*N).fill(-1),Q=new Int32Array(N*N);V[0]=0;
 for(let h=0,t=1;h<t;h++){const z=Q[h],x=z%N,y=z/N|0;
  for(const i of I){const j=(x+a[i])%N+N*((y+b[i])%N);
   if(!j)return V[z]+1;
   if(V[j]<0){V[j]=V[z]+1;Q[t++]=j;}}
 }
}
for(const [k,value] of [[3,41],[4,35]]){
 let best=Infinity;
 for(let mask=1;mask<128;mask++){
  const I=Array.from({length:7},(_,i)=>i).filter(i=>(mask>>i)&1);
  if(I.length===k)best=Math.min(best,shortest(I));
 }
 if(best!==value)throw Error([k,best]);
}
```

Thus the new obstruction uses the *joint permutations*, not just the rank or sum of each lane independently. It leaves the original equal-ratio overlap problem open at 22 or more replacements.
