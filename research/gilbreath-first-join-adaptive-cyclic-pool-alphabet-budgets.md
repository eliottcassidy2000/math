# Feedback lowers the first join's finite-additive alphabet budgets

Use the [finite-additive pool problem](https://github.com/eliottcassidy2000/math/blob/9ea8ba8af6a63995ec394a2a1d2d1ceb1ddb48e8/research/gilbreath-first-join-optimal-finite-additive-pools.md) on i,j,k in {0,1,2,3}, with the six early heights pinned. The desired label is safe iff i,j≤2 and either k≤2 or (i,j)=(1,2). The known fixed minimum is 54 for a joint group report and 57 for a single cyclic report. Those are not the alphabet costs of a two-stage adaptive observer.

At each stage the read is an integer linear form reduced modulo a cyclic modulus. At stage two it may depend on the exact stage-one residue, and it may be omitted on pure branches. If m is the first modulus and n the largest branch modulus, define additive budget m+n and product budget mn, counting declared moduli, not used leaves. The minima are:

| Model | Additive budget | Product budget |
|---|---:|---:|
| Two fixed cyclic pools | 15 | 54 |
| At most two adaptive cyclic pools | 12 | 30 |

The fixed witness is (i+3j+5k mod 6, i+j+4k mod 9), achieving both fixed bounds. The fixed product lower bound is the cited finite-abelian certificate; the additive lower bound below does not assume invariant-factor moduli.

For the adaptive sum 12, first read i+3k mod 5. According to residue 0,1,2,3,4, read the row indexed below mod 7:
```
(1,3,5), (1,2,4), (1,2,4), (1,4,5), (1,4,3).
```
The adaptive product 30 uses 2i+5j+6k mod 10 and the following lists from residue 0 through 9, each of the form (modulus, coefficient of i, coefficient of j, coefficient of k):
```
(3,1,1,1), (3,1,1,1), (2,0,0,1), (3,1,1,0), (2,0,0,1),
(3,1,2,1), (2,1,0,0), (3,1,2,2), (2,1,0,1), (3,1,2,2).
```
This latter tree has exactly 26 used transcripts; no minimum is claimed for that separate measure. Every listed read decides the whole safe region, not merely the marked actual lift.

## Exhaustive certificate

For each proposed first row, partition the full cube by its residue. A second row works on one branch exactly if no residue contains both a safe and an unsafe point of that branch. For fixed rows the same second row must work across all branches; for feedback a different modulus and row can be chosen independently. This is a finite exact test of all lower-budget options. One-stage cyclic pools below 57 are excluded by the source certificate, so for product <30 it suffices to use first moduli at most 14 if a second read is needed; higher first moduli times any nontrivial second modulus already reach 30.

```js
const T=Array.from({length:64},(_,u)=>[u>>4,(u>>2)&3,u&3]);
const safe=T.map(([i,j,k])=>i<=2&&j<=2&&(k<=2||(i===1&&j===2)));
function form(m,a,b,c){return T.map(([i,j,k])=>(a*i+b*j+c*k)%m);}
const rows=Array.from({length:15},(_,m)=>{
 const out=[];for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)out.push(form(m,a,b,c));
 return out;
});
function separates(f, F) {
 const seen=[];
 for(const j of F) {const r=f[j];if(seen[r]!==undefined&&seen[r]!==safe[j])return false;seen[r]=safe[j];}
 return true;
}
function blocks(f,m){
 const b=Array.from({length:m},()=>[]);f.forEach((r,j)=>b[r].push(j));return b;
}
const nontrivial=F=>F.some(j=>safe[j])&&F.some(j=>!safe[j]);
function adaptivePossible(m,n){
 return rows[m].some(f=>blocks(f,m).every(F=>!nontrivial(F)||rows.slice(2,n+1).some(R=>R.some(g=>separates(g,F)))));
}
function staticPossible(m,n){
 return rows[m].some(f=>{const B=blocks(f,m).filter(nontrivial);return rows[n].some(g=>B.every(F=>separates(g,F)));});
}
for(let m=2;m<=11;m++){
 if(rows[m].some(f=>blocks(f,m).every(F=>!nontrivial(F))))throw Error("cheap single stage");
 for(let n=2;m+n<12;n++)if(adaptivePossible(m,n))throw Error(["adaptive",m,n]);
}
for(let m=2;m<=12;m++){
 if(rows[m].some(f=>blocks(f,m).every(F=>!nontrivial(F))))throw Error("cheap single stage");
 for(let n=m;m+n<15;n++)if(staticPossible(m,n))throw Error(["static",m,n]);
}
const A=blocks(form(5,1,0,3),5), coeffs=[[1,3,5],[1,2,4],[1,2,4],[1,4,5],[1,4,3]];
const possible=A.every((F,r)=>separates(form(7,...coeffs[r]),F));
const reportCount=A.reduce((n,F,r)=>n+new Set(F.map(u=>form(7,...coeffs[r])[u])).size,0);
if(!possible||reportCount!==35||!blocks(form(6,1,3,5),6).every(F=>separates(form(9,1,1,4),F)))throw Error("witness");

for(let m=2;m<=14;m++){
 if(rows[m].some(f=>blocks(f,m).every(F=>!nontrivial(F))))throw Error("cheaper single stage");
 if(m<=9&&!rows[m].length)throw Error("rows");
 const n=Math.floor(29/m);
 if(n>=2&&adaptivePossible(m,n))throw Error(["product",m,n]);
}
const B=blocks(form(10,2,5,6),10), productBank=[[3,1,1,1],[3,1,1,1],[2,0,0,1],[3,1,1,0],[2,0,0,1],[3,1,2,1],[2,1,0,0],[3,1,2,2],[2,1,0,1],[3,1,2,2]];
if(!B.every((F,r)=>separates(form(...productBank[r]),F)))throw Error("product witness");
const productLeaves=B.reduce((n,F,r)=>n+new Set(F.map(u=>form(...productBank[r])[u])).size,0);
if(productLeaves!==26)throw Error("used transcript count");
```

The cost comparison is on exact modular-read menus, not noisy thresholds or autonomous reconstruction of the prime edge. The gain comes from changing the forbidden-difference list branch by branch, not from a smaller fixed kernel.