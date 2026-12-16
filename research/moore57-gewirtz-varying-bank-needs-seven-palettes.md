# A varying Gewirtz bank needs at least seven distinct palettes

**Conditional on both Gewirtz ends.** Whenever a fixed bank of ordered slot positions is tiled by full matching strips at every row, either all row stars use the same bank palette, or the bank uses **at least seven distinct palettes**. This applies regardless of reshuffle rank and independently of the size of the bank. It extends the [two-palette veto](https://github.com/eliottcassidy2000/math/commit/91062b14fabe87f9a8d6d1836d48dae733778de6). In particular the surviving rank-73 bank cannot be tested with only two through six row-palette types. This does not rule out rank 73 or the degree-57 graph.

## Palette classes create named fixed sets

Partition the 56 row labels into positive-sized classes according to the palette used in this bank. For any class i, choose a different palette and two ordered column addresses in one strip of i that lie in distinct strips of that different palette. Such two addresses exist since both palettes partition the same bank support into strips of equal size. Transpose the two addresses to get two row-side Gewirtz matchings. Their agreement rows are exactly a union of whole palette classes, including class i and excluding at least one other class. They differ as permutations. Thus each class is contained in an admissible fixed-set union of size 1,2,4,6,8, or 14, by the [named Gewirtz census](https://github.com/eliottcassidy2000/math/commit/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5). In particular no class has size above 14. A class of size over eight must use a 14-fixed set; two such classes have distinct witnesses since they cannot fit into one 14-set.

The direct census of 120 distinct 14-fixed sets has pair intersections of size 2,4,6 only (respectively 3360,2520,1260 unordered pairs). The integer class-size filter below enumerates all partitions of 56 into at most six parts at most 14. It asks for an admissible union witnessing each class, and for a simultaneous choice of 14-unions for the >8 classes whose pairwise intersections have size 2,4,6. Only (2,6,12,12,12,12) survives. There the four 14-unions necessarily comprise the same size-two class and four disjoint size-twelve petals.

No such four-petal configuration occurs in the actual fixed sets. For each common pair of slots, strip that pair from all 14-fixed sets containing it and compute the largest disjoint subfamily of the resulting twelve-sets. The maximum over the 1540 slot pairs is three, and is attained. This is a second, named test, not a consequence of the arithmetical class sizes alone.

## Exact replay

Run the initial group and fixed-set replay from the cited Gewirtz census through the construction of largest. Append the following; it checks the exact intersection histogram, the maximal petal count, and the class-size filter.

```js
function pop(x){let i=0;while(x){x&=x-1n;i++;}return i;}
const hist2={};
for(let i=0;i<largest.length;i++)for(let j=0;j<i;j++){
 const k=pop(largest[i]&largest[j]);hist2[k]=(hist2[k]||0)+1;
}
if(JSON.stringify(hist2)!==JSON.stringify({2:3360,4:2520,6:1260}))throw Error("intersection census");
let best=0;
for(let a=0;a<56;a++)for(let b=a+1;b<56;b++){
 const m=(1n<<BigInt(a))|(1n<<BigInt(b));
 const x=largest.filter(z=>(z&m)===m).map(z=>z^m);
 function pack(i,u,k){
  best=Math.max(best,k);
  for(;i<x.length;i++)if(!(u&x[i]))pack(i+1,u|x[i],k+1);
 }
 pack(0,0n,0);
}
if(best!==3)throw Error("petal census");
const ok=new Set([1,2,4,6,8,14]),out=[];
function check(a){
 const n=a.length,sums=Array(1<<n).fill(0);
 for(let j=1;j<sums.length;j++){const b=j&-j;sums[j]=sums[j^b]+a[31-Math.clz32(b)];}
 if(a.some((_,i)=>!sums.some((s,j)=>(j&(1<<i))&&ok.has(s))))return;
 const ix=a.flatMap((k,i)=>k>8?[i]:[]),selected=[];
 function dfs(d){
  if(d===ix.length){out.push([a.slice(),selected.slice()]);return true;}
  for(let j=1;j<sums.length;j++)if(sums[j]===14&&(j&(1<<ix[d]))&&selected.every(k=>[2,4,6].includes(sums[j&k]))){
   selected.push(j);if(dfs(d+1))return true;selected.pop();
  }
  return false;
 }
 dfs(0);
}
function visit(n,k,m,a){
 if(!k){if(!n)check(a);return;}
 for(let j=m;j<=14&&j<=n/k;j++)visit(n-j,k-1,j,[...a,j]);
}
for(let k=1;k<=6;k++)visit(56,k,1,[]);
if(JSON.stringify(out)!=="[[[2,6,12,12,12,12],[5,9,17,33]]]")throw Error("class census");
```

The [exact opposite-bank refinement](https://github.com/eliottcassidy2000/math/commit/741722e2d9ffd484217b42ccf36f024f3c76c8da) supplies fixed named support whenever both axes already come with permanent banks. The result also applies with the entire palette as one bank, so it is not conditional on that refinement. The next test at rank 73 is whether the single surviving low-rank span can contain seven different full palettes; the arithmetic of the class sizes is not a proof that it can.
