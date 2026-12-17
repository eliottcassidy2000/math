# Physical probes need six or eight fourth cells, not three or five bits

The [four-coset seam](https://github.com/eliottcassidy2000/math/blob/60d44134e4eadbbb34c8eaf41988ba412e5c284e/research/lonely-runner-four-coset-tensor-seam-recursion.md) has seven decision signatures or seventeen exact count signatures. An arbitrary encoder can report their names in three or five bits. Now restrict the observer: each fixed probe must choose an actual fourth gain pair and read that one completion value. The exact optimum is **six physical probes for decision signatures** (16 optimal banks) and **eight for count signatures** (four optimal banks). For example the lexicographically listed gain pairs
```
00, 01, 02, 03, 11, 13
```
give a six-probe decision bank; adding 22 and 33 gives an eight-probe count bank.

## A short lower certificate that does not trust a search

Use the explicit completion vectors in the audit replay below. Among count signatures there are pairs differing only at 00, 11, 22, or 33, respectively; these four probes are all mandatory. There are further pairs with differing coordinates exactly {01,23} and {03,12}; each pair of probes demands at least one choice. Finally 02 and 13 are individually mandatory: the normalized signature supported only at {11,33} differs from the signature with the same two counts and the addition at 02; an analogous pair has an addition at 13. These independent requirements total eight, and all four choices of one probe from each of the two interchangeable pairs work.

For decision signatures, the two probes 02 and 13 are likewise mandatory. Either 01 or 23 is needed, and either 03 or 12. Two more probes are needed, one from {00,22} and one from {11,33}. These disjoint requirements total six, and every roster satisfying them works.

The replay constructs the discrepancy masks and checks that each claimed required group actually occurs as the entire disagreement set for a pair, rather than assuming it from rank. It proves all sufficiencies by checking the finite masks. Unlike the [Smith profile](https://github.com/eliottcassidy2000/math/blob/0985fb52922d18a0a48ef85a24f2f0436189519e/research/lonely-runner-four-coset-tensor-smith-dyadic-loss.md), this budget permits no arbitrary linear combinations.

```js
const P=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)P.push([a,b]);
function count(a){
 const w=Array(4).fill(0);
 function dfs(i){
  if(i===8)return 1;
  const j=i>>1,l=j>>1,r=2+(j&1);let z=0;
  for(let x=0;x<4;x++){
   const s=1<<x,t=1<<((x+a[i])%4);
   if((w[l]&s)||(w[r]&t))continue;
   w[l]^=s;w[r]^=t;z+=dfs(i+1);w[l]^=s;w[r]^=t;
  }
  return z;
 }
 return dfs(0);
}

const A=[];for(const a of P)for(const b of P)for(const c of P)A.push(P.map(d=>count([...a,...b,...c,...d])));
function census(rows,groups,target){
 const U=[...new Map(rows.map(x=>[x.join(),x])).values()], D=new Set();
 for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)
  D.add(U[i].reduce((m,x,l)=>m|(x!==U[j][l]?1<<l:0),0));
 const all=[];for(let s=0;s<1024;s++)if([...D].every(d=>d&s))all.push(s);
 const min=Math.min(...all.map(a=>a.toString(2).replace(/0/g,"").length));
 const F=all.filter(s=>s.toString(2).replace(/0/g,"").length===min);
 if(min!==target[0]||F.length!==target[1])throw Error("budget");
 if(groups.some(g=>!D.has(g)))throw Error("unwitnessed mandatory group");
}
const e=i=>1<<i;
census(A,[e(0),e(4),e(7),e(9),e(2),e(6),e(1)|e(8),e(3)|e(5)],[8,4]);
census(A.map(r=>r.map(x=>+!!x)),[e(2),e(6),e(1)|e(8),e(3)|e(5),e(0)|e(7),e(4)|e(9)],[6,16]);
```
