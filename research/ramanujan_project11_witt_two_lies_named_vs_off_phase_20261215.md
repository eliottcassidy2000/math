# Two lies in the shared-donor transverse bank

The [shared-donor observer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f70cb50e1df41dd677bc1a843c1e532a4dc54ba5/notes/project11-shared-witt-donor-phase-transverse-observer.md) at p=5 reads the five values of an arbitrary quadratic over F_5. With two adversarial errors, named phase queries need exactly **9** reads even adaptively with repetitions. Multiplicities (2,2,2,2,1) attain 9: any difference has at most two roots and hence distance at least 5. The exact adaptive lower bound is reproduced below.

If *new, genuinely available linear forms before corruption* can be read, the exact fixed budget is **8**, and every optimal fixed bank needs at least two off-phase forms. In monomial coefficient coordinates use (1,j,j²) for all five j, repeat (1,0,0), and append (1,0,1),(1,1,0). Each projective hyperplane has at most three of these columns, as the replay checks. Seven columns at distance 5 would form a seven-point arc in PG(2,5): duplicates or zero columns already force three on a hyperplane. A seven-point arc has no tangents (the six lines through each member are all secants), impossible by counting its seven points on the lines through an external point. For the eight-query statement, seven or more phase queries put total weight at least four on at most two phase points, again too much. Taking a linear combination of *already corrupted phase reports* is not an off-phase query in this model.

The recursion keeps candidate sets at each exact disagreement count. A possible strategy must have a winning continuation for every answer to some query; all five phases, including repeats, are tested. A polynomial with e lies left occupies ∑ binom(d,j)4^j transcripts for j≤e and d further queries, even under adaptivity, as distinct corruption patterns yield distinct answer histories. Candidate transcripts must be disjoint. Two surviving candidates with a combined lie allowance at least d can always be kept consistent for d queries by alternating whose prediction is reported. These are safe prunes. Normalize the first query and response to (0,0) by translating phase and adding a constant.

~~~js
const U=(1n<<125n)-1n,M=Array.from({length:5},()=>Array(5).fill(0n));
for(let i=0;i<125;i++)for(let x=0;x<5;x++)
 M[x][(i%5+Math.floor(i/5)%5*x+Math.floor(i/25)*x*x)%5]|=1n<<BigInt(i);
function pc(s){let k=0;while(s){s&=s-1n;k++;}return k;}
const W=Array.from({length:10},(_,d)=>[1+4*d+8*d*(d-1),1+4*d,1]);
const V=(s,d)=>s.reduce((a,v,i)=>a+pc(v)*W[d][i],0), mem=new Map;
function go(s,d){
 const c=s.map(pc);
 if(c[0]+c[1]+c[2]<=1)return true;
 if(V(s,d)>5**d)return false;
 const e=[...Array(Math.min(2,c[0])).fill(2),...Array(Math.min(2,c[1])).fill(1),0,0];
 if(e[0]+e[1]>=d)return false;
 const key=d+':'+s.join(',');
 if(mem.has(key))return mem.get(key);
 for(let x=0;x<5;x++){
  const z=M[x].map(t=>[s[0]&t,(s[1]&t)|(s[0]&~t),(s[2]&t)|(s[1]&~t)]);
  z.sort((a,b)=>V(b,d-1)-V(a,d-1));
  if(z.every(v=>go(v,d-1))){mem.set(key,true);return true;}
 }
 mem.set(key,false);return false;
}
if(go([M[0][0],U^M[0][0],0n],7))throw Error('adaptive eight');
const bank=[...[0,1,2,3,4,0].map(j=>[1,j,j*j%5]),[1,0,1],[1,1,0]];
for(let i=1;i<125;i++){
 const v=[i%5,Math.floor(i/5)%5,Math.floor(i/25)];
 if(bank.filter(w=>w.reduce((r,x,k)=>r+x*v[k],0)%5===0).length>3)throw Error(i);
}
~~~

The projective incidence step uses the same line-counting distinction as the [one-short arc completion](https://github.com/eliottcassidy2000/math/blob/f0d4f6af83a0f6fbabac50926e5b3d41fcb5b5e9/research/ramanujan_project11_witt_one_short_arc_completion_20261215.md), but this is an observer construction only. It does not show that the integral chart supplies the two off-phase forms or make another face collinear.
