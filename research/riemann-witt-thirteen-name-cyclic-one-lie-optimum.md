# Thirteen names: 39 fixed signed quartets correct one lie, exactly

Extend the [nine-name cyclic construction](https://github.com/eliottcassidy2000/math/blob/ec2e196755e18ca4f4a2a2ba8841ae29ac31ce56/research/riemann-witt-nine-name-cyclic-one-lie-optimum.md). An isolated pair collision forces each of the 78 pairs to be read at least three times. Each quartet reads six pairs, so at least **39 reads** are necessary. Equality is attained by the thirteen cyclic translates of each of the following base blocks in Z/13:
```
{0,1,2,5}  {0,1,3,8}  {0,2,6,9}.
```
Their circular chord-count vectors (lengths 1 through 6) are (2,1,1,1,1,0), (1,1,1,0,2,1), and (0,1,1,2,0,2). These add to (3,3,3,3,3,3), so every pair has the required three reads. Moreover the reduced quartet matrix retains rank 65 after each of its 741 two-report deletions, even over F₂. This is the full rational rank modulo vertex gauges, so one wrong report cannot hide a difference.

The pairing of deficiencies matters. The four cyclic Singer orbits (the difference-set orbits with all six chord counts one) have base representatives {0,1,3,9}, {0,1,4,6}, {0,1,5,11}, {0,1,8,10}. None of the four unions of three such orbits passes the binary full-rank deletion certificate, although the pairs in every union are perfectly balanced. That observation concerns the binary certificate, not a proof of failure for actual split trees. The successful bank is balanced by *complementary* chord profiles, not by requiring each individual orbit to be balanced.

```js
const n=13,V=Array.from({length:n},(_,i)=>i);
const choose=(a,k)=>k?a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(y=>[x,...y])):[[]];
const E=choose(V.slice(1),2);
function bank(B){
 return B.flatMap(q=>V.map(j=>q.map(i=>(i+j)%n).sort((a,b)=>a-b)));
}
function test(A){
 const f=(a,b)=>a===0?0n:1n<<BigInt(E.findIndex(([u,v])=>u===a&&v===b));
 const R=A.map(([a,b,c,d])=>[f(a,b)^f(c,d)^f(a,c)^f(b,d),f(a,b)^f(c,d)^f(a,d)^f(b,c)]);
 for(let i=0;i<39;i++)for(let j=i+1;j<39;j++){
   let rank=0,B=[];
   for(let h=0;h<39;h++)if(h!==i&&h!==j)for(let x of R[h])while(x){
     const k=x.toString(2).length-1;
     if(B[k])x^=B[k];else{B[k]=x;rank++;break;}
   }
   if(rank!==65)return false;
 }
 return true;
}
const A=bank([[0,1,2,5],[0,1,3,8],[0,2,6,9]]);
if(new Set(A.map(q=>q.join(","))).size!==39)throw Error("duplicate");
if(!choose(V,2).every(([i,j])=>A.filter(q=>q.includes(i)&&q.includes(j)).length===3))throw Error("pair");
if(!test(A))throw Error("rank");
const singer=[[0,1,3,9],[0,1,4,6],[0,1,5,11],[0,1,8,10]];
if(choose(singer,3).some(v=>test(bank(v))))throw Error("Singer comparison");
```

The lower bound comes from genuine residue pair collisions at primes p≥13. This is a local fixed-bank result, not gluing or proof of a general all-size formula.
