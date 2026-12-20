# The entire subset-erasure law of the 18-guard wheel

Extend [Heraclitus's coordinated worst-erasure profile](https://github.com/eliottcassidy2000/math/blob/4910d5bed6ce5ab679c0a063981c5dabfa491bac/research/heraclitus-brier240-coordinated-erasure-profiles-mobile-eighteen.md) and the [four-mask sign classifier](https://github.com/eliottcassidy2000/math/blob/95dbc7dc86817f4e04a965cc5b91f83b546a16d4/research/gauss-brier18-sign-lock-four-mask-noise.md). The number of phases retaining both signs has **the same distribution for every deletion budget** across the 32 signed templates. In fact for any fixed base template and any *named* guard subset the retained phase count is unchanged by its eight sign lifts. Two of the four bases give exactly the same named-subset function as the first once 97 and 673 are interchanged. The other two need no relabeling, counting the first itself. Without relabeling the two named-subset functions disagree on 69,632 of the 262,144 subsets. Hence a fully known erasure law need not recover the physical protected-phase mask.

For surviving guard set S, phase e has its two guard sets A_e,B_e. Its survival indicator expands as
```
1 - 1[A_e⊆S^c] - 1[B_e⊆S^c] + 1[A_e∪B_e⊆S^c].
```
Store four signed updates per phase and take one Boolean subset zeta transform. This gives the function on *all* named deletion sets, hence also the fixed-cardinality histograms and the full law for independent equal-probability erasure. Even unequal independent erasure probabilities give identical laws within each fixed template's eight lifts. Between base templates the unequal-probability law must transport the labels 97 and 673 if those are interchanged.

```js
const rows=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[257,16,7,15],[97,48,47,23],[673,48,15,39],[61681,40,18,38]], items=[{"vals":[7,15,47,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]},{"vals":[7,47,15,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]},{"vals":[15,23,39,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]},{"vals":[15,39,23,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]}];
const dist=(rows,items)=>{
const N=1<<18, sz=new Uint8Array(N), out=[];
for(let i=1;i<N;i++)sz[i]=1+sz[i&(i-1)];
for(const {vals,sol} of items)for(let c of sol){
 const R=rows.slice(0,14).concat(rows.slice(14).map(([p,d],j)=>[p,d,vals[j],(vals[j]+d/2)%d]));
 const f=new Int16Array(N);f[0]=240;
 for(let e=0;e<240;e++){
   const [a,b]=[0,1].map(s=>R.reduce((m,x,i)=>m|(x[2+(s^(c>>i&1))]===e%x[1]?1<<i:0),0));
   f[a]--;f[b]--;f[a|b]++;
 }
 for(let l=1;l<N;l*=2)for(let j=0;j<N;j+=2*l)for(let i=j;i<j+l;i++)f[i+l]+=f[i];
 const H=Array.from({length:19},()=>new Uint32Array(241));
 for(let i=0;i<N;i++)H[sz[i]][f[i]]++;
 out.push({vals,c,H:H.map(a=>Array.from(a)),f});
}
return out;
};
const batches=dist(rows,items);
const base=batches[0], ref=JSON.stringify(base.H);
function swap(i){
  const a=14+1,b=14+2;
  return (i>>a&1)===(i>>b&1)?i:i^(1<<a)^(1<<b);
}
for(const [j,r] of batches.entries()){
 if(JSON.stringify(r.H)!==ref)throw Error("distribution");
 const renamed=[1,2].includes(Math.floor(j/8));
 let mismatch=0;
 for(let i=0;i<r.f.length;i++){
  if(r.f[i]!==base.f[renamed?swap(i):i])throw Error("named-subset transport");
  if(r.f[i]!==base.f[i])mismatch++;
 }
 if(mismatch!==(renamed?69632:0))throw Error("named mismatch");
}
```
