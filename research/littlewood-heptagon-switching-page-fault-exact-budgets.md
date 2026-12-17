# Erased or wrong triangulations: exact heptagon switching budgets

In the [polygon switching readout](https://github.com/eliottcassidy2000/math/blob/0b5a43ed3658ccbd2dcccb51aaa014ef4ec88ea2/research/littlewood-tournament-switching-polygon-triangulation-rank.md), each read is a whole labeled list of triangle XORs from one triangulation. Reads use distinct triangulations. A wrong report may arbitrarily change the whole list. Erasures name their missing page.

**Distance equals minimum diagonal multiplicity.** The full switching coordinates can be taken as the boundary bit and one cycle bit for each diagonal (close it by a boundary arc). The bit vector on one page is zero if and only if the boundary bit and every diagonal bit on that page vanish. Therefore a nonzero codeword with changed boundary is seen on every page; one with a changed diagonal is seen on at least all its pages. The single changed coordinate of least multiplicity attains the minimum. Thus t replaced reports and s erasures require and suffice to have every diagonal appear at least r=2t+s+1 times. Necessity is the standard disjoint-ball test: erase enough differing reports and split the remaining differences between the two hypothetical messages. Sufficiency follows because any two candidate transcripts differ in more than 2t surviving coordinates. This is a whole-page distance, not the number of wrong triangle bits.

**One-erasure law for every n≥5.** Exactly n pages are needed. Counting diagonal incidences gives a lower bound of n. For each s mod n take the chords whose endpoint sums are s or s+1 mod n. These form a noncrossing page by the alternating-endpoint argument. Each class has (n−3)/2 diagonals if n is odd, while the even-n classes have n/2−1 or n/2−2, alternating. Count by pairing each vertex a with s−a and removing self-pairs and boundary edges. Hence each union has n−3 diagonals and is already a triangulation; all n are distinct for n≥5 since every residue class has a diagonal. Each diagonal lies on exactly two pages. At n=4 the two triangulations each carry a private diagonal, so distinct pages cannot tolerate erasure.

**Complete distinct-page budget for the heptagon.**
```
r required:   1  2   3   4   5   6   7   8   9  10
pages min:    4  7  11  14  18  21  25  28  35  42
```
For r≤8, the incidence lower bound ceil(14r/4) is attained by the explicit witnesses below. For the last two entries use the seven long diagonals (circular separation 3). Each belongs to exactly C₂C₃=10 pages by cutting along it. Every triangulation uses at least one long diagonal: four short diagonals would require four nonadjacent separated ear tips on a 7-cycle (two short diagonals with adjacent ear tips cross). To reach r=9 one may delete at most seven pages: every deleted page uses at least one long diagonal and each long diagonal can tolerate only one deletion. At r=10 no deletion is allowed. The listed sets attain those bounds. For r>10 there is no such bank.

This treats the ambiguity carried by a polygon coordinate, not by the Fano observer or an unlabeled tournament. In particular a single corrupted **page** needs eleven reads although a single erased one needs seven. The counting obstruction at high distance is the **long** diagonal class, not the number of Catalan pages.

## Replay of the ten explicit upper witnesses

```js

const N=7;
function tris(a,b){
 if(b-a<2)return [[]];
 let out=[];for(let c=a+1;c<b;c++)for(const L of tris(a,c))for(const R of tris(c,b))out.push([...L,...R,[a,c,b]]);
 return out;
}
const T=tris(0,N-1), E=[];for(let i=1;i<N;i++)for(let j=i+1;j<N;j++)E.push([i,j].join());
const m=t=>t.reduce((r,i,k)=>r|t.slice(k+1).reduce((u,j)=>i?u|1<<E.indexOf([i,j].join()):u,0),0);
const rank=A=>{const B=[];for(let x of A){while(x){let k=31-Math.clz32(x);if(B[k])x^=B[k];else{B[k]=x;break;}}}return B.filter(Boolean).length;};

const diag=(i,j)=>j-i!==1&&j-i!==6;
const D=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(diag(i,j))D.push([i,j].join());
const sets=T.map(F=>[...new Set(F.flatMap(t=>t.flatMap((i,k)=>t.slice(k+1).filter(j=>diag(i,j)).map(j=>D.indexOf([i,j].join())))))]);

const banks=[[12,17,21,38],[1,9,18,19,27,32,37],[3,5,13,15,18,22,23,27,29,31,40],[0,3,10,12,15,17,20,21,23,27,29,32,38,40],[0,3,5,10,12,15,17,18,19,20,23,26,27,28,31,32,38,41],[0,1,3,10,12,13,15,17,18,19,21,22,23,24,26,28,29,32,37,40,41],[0,1,3,9,10,12,13,15,16,17,18,19,20,21,22,23,24,26,28,29,31,37,38,40,41],[0,1,3,4,9,10,12,13,14,15,17,18,19,20,21,22,23,24,26,27,28,29,31,32,37,38,40,41],[0,1,2,3,4,5,7,9,10,12,13,14,15,17,18,19,20,21,22,23,24,26,27,28,29,30,31,32,33,35,37,38,39,40,41],[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41]];
const target=[4,7,11,14,18,21,25,28,35,42];
for(let r=1;r<=10;r++){
 const W=banks[r-1], cov=Array(14).fill(0);
 for(const i of W)for(const d of sets[i])cov[d]++;
 if(new Set(W).size!==target[r-1]||Math.min(...cov)<r)throw Error(r);
}
```
