# Three near neighbors: exact optimum in the missing coprime branch

On a circle of circumference 2a, let N=3m+1 with m≥2, and require k=N−2 surviving agreements in the [calibrated circle problem](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md). The exact supremum of its geometric parameter is

    g = a−a/m.

Distinct anchors attain it precisely for N=7,10,13,16. For all N≥19 in this family it is a limit only. This solves the N−(k−1)=3 branch that has 2q>N in the [modular-inverse bound](https://github.com/eliottcassidy2000/math/blob/ea774029f062fc48f43616206ca08dfac5ac3ac9/research/calibrated-circle-coprime-modular-inverse-sharp-deficit.md): here q=2m. At N=4 the separate k=2 answer is 3a/5.

## Two short pairs force the stronger deficit

Scale the gaps by c=a−g. The short-arc condition is that every three consecutive normalized gaps sum to at most 2. The antipodal-rank condition is that each anchor has at least three other anchors at distance at most c in physical units. Call an address i *good* if the pair of normalized gaps starting at i has sum ≤1. Among the three nearby neighbors of any anchor, at least two are in the same direction, so i or i−2 must be good. Thus at least ceil(N/2) sites are good.

There must be two good addresses whose positive difference in the usual index order is 2 mod 3. Otherwise, among the selected indices, each residue must precede its cyclic successor whenever both are present; all three classes cannot coexist. With just two classes there is one switch from the earlier class to the later class, for a total of at most m+1 selected positions. Indeed each complete block of three contributes at most one except possibly at the switch. If the extra last index N−1 is selected in addition, the earlier class can share the switch block with the later class only when it has the lower within-block index; the only permissible order ending in class 0 is 2 then 0, for which it cannot. A single class also contributes at most m+1. This contradicts ceil(N/2)>m+1.

Take the two good pairs as pieces of a cyclic tiling. Each pair consumes two gaps, their starting addresses differ by 2 mod 3, and N≡1 mod 3. Both leftover runs therefore tile by triples, with m−1 triples total. The sum of all normalized gaps is at most 1+1+2(m−1)=2m. Thus c≥a/m.

This is sharp on the closed gap simplex: use one block (0,1,0,1) followed by m−1 copies of (0,1,1). There are no three adjacent ones, and no two bad-pair starts at distance two. All single gaps are ≤1, so one good pair and the opposite single gap give three nearby anchors at each site, retaining slot multiplicity even at a zero gap. The constraints are continuous on indexed multisets. Positive gaps obtained by small uniform perturbation approach the value.

## Distinctness and the finite local certificate

For positive gaps at optimal total 2m, all pairs and triples in **any** permissible tiling above must individually be tight. If i,i+1 are both good, the triple beginning at i has sum at most 2−x_(i+1)<2. Consequently it cannot occur in any tiling. In particular the circular good/bad word forbids two more good sites i+j and i+h with

    3≤j<h≤N−2,  j≡0 mod 3,  h≡2 mod 3,

after two adjacent good starts i,i+1. Such sites would allow a tiling that starts with the triple at i, then uses exactly those two good pairs and triples in all intervening gaps. The reverse pattern is forbidden as well, by reflecting the layout.

For N≥19 these necessary conditions apply on every consecutive window of length 18. In the length-17 overlap graph, forbid bad sites two apart and the forward and reverse obstruction above. Repeatedly deleting zero-indegree and zero-outdegree vertices leaves just a single 3-cycle, the period (0,1,1). A circular word read from this graph therefore has length divisible by 3, impossible at N=3m+1. The finite certificate only tests necessary conditions and is uniform in N.

For the four smaller eligible orders, the following positive normalized gaps attain the bound; the denominator applies to the entire row.

| N | denominator | numerators |
|---:|---:|---|
|7|7|4,3,4,5,2,5,5|
|10|5|3,2,3,2,3,5,2,3,2,5|
|13|13|7,6,7,6,13,7,6,7,13,6,7,6,13|
|16|2|(1,1,1,2) repeated four times|

## Exact replay

```js

function graph(L){
 const m=(1<<(L-1))-1,N=m+1;
 const inD=new Uint8Array(N),out=new Uint8Array(N),edges=[];
 function check(a){
  for(let j=0;j+2<L;j++)if(!(a>>j&1)&&!(a>>(j+2)&1))return false;
  for(const dir of [1,-1]){
   const g=i=>a>>(dir===1?i:L-1-i)&1;
   for(let i=0;i+5<L;i++)if(g(i)&&g(i+1)){
    let S=false;for(let j=3;i+j<L;j++){
     if(j%3===0&&g(i+j))S=true;
     if(S&&j%3===2&&g(i+j))return false;
    }
   }
  }return true;
 }
 for(let a=0;a<(1<<L);a++)if(check(a)){
  const s=a&m,t=a>>1;inD[t]++;out[s]|=1<<(a>>(L-1));edges.push([s,t]);
 }
 const Q=[];for(let s=0;s<N;s++)if(!inD[s])Q.push(s);
 for(let k=0;k<Q.length;k++){
  const s=Q[k];
  for(let x=0;x<=1;x++)if(out[s]>>x&1){const t=(s>>1)|(x<<(L-2));if(!--inD[t])Q.push(t);}
 }
 const S=Array.from({length:N},(_,i)=>i).filter(i=>inD[i]);
 return S.map(i=>[i,edges.filter(([s,t])=>s===i&&inD[t]).map(z=>z[1])]);
}

let H=new Map(graph(18)),changed=true;
while(changed){
 changed=false;
 for(const [i,ts] of H)if(!ts.some(t=>H.has(t))){
  H.delete(i);changed=true;
 }
}
const clock="011011011011011011011";
const want=[0,1,2].map(i=>{
 const b=clock.slice(i,i+17);
 return parseInt([...b].reverse().join(""),2);
});
if(H.size!==3||want.some((x,i)=>{
 const E=(H.get(x)||[]).filter(t=>H.has(t));
 return E.length!==1||E[0]!==want[(i+1)%3];
}))throw Error("cycle certificate");
for(const [d,w] of [[7,[4,3,4,5,2,5,5]],[5,[3,2,3,2,3,5,2,3,2,5]],
 [13,[7,6,7,6,13,7,6,7,13,6,7,6,13]],[2,Array(4).fill([1,1,1,2]).flat()]]){
 const N=w.length,g=i=>w[(i+N)%N],good=i=>g(i)+g(i+1)<=d;
 if(w.reduce((a,x)=>a+x,0)!==2*d*(N-1)/3)throw Error("sum");
 for(let i=0;i<N;i++)
  if(g(i)<=0||g(i)>d||g(i)+g(i+1)+g(i+2)>2*d||(!good(i)&&!good(i-2)))
   throw Error("witness");
}
```

For N≡0 mod 3 with k=N−2 the previously known gcd ceiling is a limit, and for N≡2 mod 3 the modular-inverse formula with 2q<N applies. The argument here does not optimize the missing modular-inverse branch for other values of N−k.
