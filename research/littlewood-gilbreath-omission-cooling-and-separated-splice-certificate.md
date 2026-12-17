# Binary cooling certifies isolated omissions through prime 999,983

The [direct omission replay](https://github.com/eliottcassidy2000/math/blob/652f2863102277ee2542afd37fc52eabed34a6f7/research/gilbreath-leading-wall-one-omission-census-and-two-omission-reset.md) went to prime 11,987. A finite-depth splice certificate reaches 999,983 and covers arbitrarily many sufficiently separated omissions within that prefix. Its key distinction from the [packed right-edge reset](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/research/gilbreath-actual-prime-reset-packed-pascal-tail.md) is that it checks the cooling of a **whole row** on each edited tape, not only a cap on the next appended value.

## Exact finite claims

Keep primes 2 and 3. Among the **78,495** single omissions with a later endpoint at most 999,983, only the same four cause any non-unit leading entry: omitting 5, 7, 11, or 23 fails immediately at 7, 11, 13, or 29 respectively (leading entry 3). No delayed first failure occurs in this range. The genuine half-gap tape is entirely binary at depth 94. All single-omission tapes are entirely binary at depth **114**, including the four that fail early. For the variants, the least depth at or above 94 that is binary has this histogram:
```
94:78442  96:21  97:4  98:4  99:1  100:12  101:1
102:4    104:1  105:2  106:1  114:2
```
In addition, omit any number of primes through 999,983, with any two omitted primes at least **116 indices** apart in the original prime list. If none of 5,7,11,23 is omitted then every leading entry is still 1. If one of the four is omitted then the corresponding immediate first failure still occurs. Removing the last endpoint alone is just truncation.

## Splice and locality proof

Index the odd primes from p_0=3. The half-gap tape has entry (p_(i+1)−p_i)/2. Omitting p_(j+1) replaces entries j,j+1 by their sum at index j. Write D for adjacent absolute difference. Each depth-d output is a function of exactly the contiguous input window of length d+1 beginning at its output index. The only cells not copied from the genuine row at index i or i+1 are those whose window contains j. They form the triangular band j−d≤i≤j clipped to valid addresses. Their parents are either in the previous band or taken from the original row with the appropriate shift. Thus compute all changes through depth H using O(H²) operations per splice after storing the genuine rows. Once a whole row is binary, every subsequent row is binary, by closure of {0,1} under D. This certifies every later terminal prefix because truncation does not alter the dependency window of any defined cell.

For spaced multiple omissions, the merged gap positions in the retained tape differ by at least 115 between successive splices. A length-115 dependency window at depth 114 can contain at most one merged gap. If it contains none, it gives a genuine output. If it contains one, the entire input window occurs unchanged in the single-omission tape with that splice, so the output is also binary. At lesser depths each leading half-gap dependency window similarly contains at most one splice. Its leading normalized value is therefore a leading value of a genuine or singly edited prefix. The four early exceptions are unchanged, since their first bad terminal occurs before any other allowed splice.

The raw wall transfer is exact: after a leading 1, the next ordinary leading entry is |1−2u| with u the next normalized half-gap apex. Thus u=0 or 1 preserves the wall and u≥2 first breaks it. Closing the entire normalized row after a shallow depth is not a proof that actual primes cool globally at a fixed depth; indeed the inspected cooling horizon includes a finite endpoint. The result cannot be used to remove nearby omissions, such as the two omissions 59,67 in the previous audit.

## Replay

```js
function audit(N,H){
const S=new Uint8Array(N+1), p=[];for(let x=2;x<=N;x++)if(!S[x]){if(x>2)p.push(x);if(x*x<=N)for(let y=x*x;y<=N;y+=x)S[y]=1;}
const a=[Uint16Array.from(p.slice(1),(x,i)=>(x-p[i])/2)];let genuine=-1;
for(let d=1;d<=H;d++){const b=a[d-1],c=new Uint16Array(b.length-1);let hot=0;for(let i=0;i<c.length;i++){c[i]=Math.abs(b[i+1]-b[i]);hot|=+(c[i]>1);}if(!hot&&genuine<0)genuine=d;a.push(c);}
let previous=new Uint16Array(H+3),current=new Uint16Array(H+3);const failures=[],hotCases=[],depth=new Int32Array(H+1);
for(let j=0;j<p.length-2;j++){let lo=j,hi=j;previous[0]=a[0][j]+a[0][j+1];let hot=+(previous[0]>1),d=0,first=j===0&&hot?[p[j+1],p[2],previous[0],0]:null;
for(d=1;d<=H;d++){const L=Math.max(0,j-d),R=Math.min(j,p.length-3-d),src=a[d-1];hot=0;
for(let i=L;i<=R;i++){const x=i<lo?src[i]:i>hi?src[i+1]:previous[i-lo], k=i+1;const y=k<lo?src[k]:k>hi?src[k+1]:previous[k-lo];const z=Math.abs(x-y);current[i-L]=z;hot|=+(z>1);}
if(!first && L===0 && R>=0 && current[0]>1)first=[p[j+1],p[d+2],current[0],d];
[previous,current]=[current,previous];lo=L;hi=R;
if(d>=genuine&&genuine>=0&&!hot)break;
}if(first)failures.push(first);if(d>H)hotCases.push(p[j+1]);else depth[d]++;
}
return {N,top:p.at(-1),odds:p.length,genuine,failures,hotCases,last:depth.findLastIndex(x=>x),depth:[...depth.entries()].filter(x=>x[1])};
}
const ans=audit(1000000,160);
if(ans.top!==999983||ans.odds!==78497||ans.genuine!==94||
   ans.last!==114||ans.hotCases.length||
   JSON.stringify(ans.failures)!=="[[5,7,2,0],[7,11,2,1],[11,13,2,2],[23,29,2,6]]")
   throw Error(JSON.stringify(ans));
console.log(ans);
```
