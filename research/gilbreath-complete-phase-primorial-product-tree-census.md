# Exact two-ended cap-18 primorial census through twenty million

This extends [the repaired complete-packet tariff](https://github.com/eliottcassidy2000/math/commit/639f8dcf3d3a1db06089852de682db6998a55731) with a product-tree scan. **Through L=20,000,000**, the full exceptions to multiplier one in the two eligible length classes are:

| phase | eligible L | nonunit tariffs (L,multiplier) |
| --- | --- | --- |
| 0 | 3 mod 8 | (3,4), (315,2), (659,2) |
| 4 | 7 mod 8 | (15,3), (135,3), (316767,2) |

These are exact finite lists, not claims of exhaustiveness over all lengths. For large L, the exceptional prime is p=L+2. It follows that phase 0 must filter p≡5 mod 8 and phase 4 must filter p≡1 mod 8. Testing the forbidden residues without this eligibility filter gives three real raw hits that are not packet exceptions: p=719 with P_p=−52/3, p=16567 with P_p=−13, and p=25523 with P_p=−52/3. In particular, the phase-4 multiplier-three condition can occur as a raw residue, but its hit at 16567 has the wrong phase. There is no large eligible multiplier-three hit in this census.

## Products before residues

P_p is the product of odd primes strictly below p. Rather than separately recomputing that product at each p, form a balanced binary product tree on the primes in increasing order. At a block with product LR and incoming prefix residue x, the left child receives x mod L and the right child receives xL mod R. The exact integer prefix product reduces to x modulo the parent product, so both children receive the correct reductions. Start with x=1. At every leaf the incoming value is precisely P_p mod p. Pad the search through p=20,000,002 to include every L≤20,000,000; these last two candidate integers are composite. There are 1,270,606 odd primes in range. The complete head and moving suffix are checked directly at small L, where the large-prime rational-hole theorem does not apply.

```js
function sample(N){
const Z=new Uint8Array(N+1),p=[];for(let j=2;j<=N;j++)if(!Z[j]){if(j>2)p.push(j);if(j*j<=N)for(let k=j*j;k<=N;k+=j)Z[k]=1;}
const T=[p.map(BigInt)];while(T.at(-1).length>1){const a=T.at(-1),b=[];for(let i=0;i<a.length;i+=2)b.push(i+1<a.length?a[i]*a[i+1]:a[i]);T.push(b);}
const out=[];function go(l,i,r){if(l===0){let q=p[i];if(q<=465)return;let v=Number(r),r0=v===q-26||v===q-20||(4*v+35)%q===0,r4=v===q-11||v===q-26||v===q-13||(3*v+52)%q===0;if(r0||r4)out.push([q,q-2,v,signed(v,q),+r0,r4?(v===q-13?3:2):1]);return;}
const a=T[l-1],j=2*i,L=a[j],R=a[j+1];go(l-1,j,r%L);if(R)go(l-1,j+1,(r%R)*(L%R)%R);}
function signed(v,p){return v<=p/2?v:v-p;}
go(T.length-1,0,1n);return {N,count:p.length,out};}
const R=sample(20000002);
const A=[[661,659,635,-26,1,2],[719,717,462,-257,0,2],
 [16567,16565,16554,-13,0,3],[25523,25521,16998,-8525,0,2],
 [316769,316767,316743,-26,1,2]];
if(R.count!==1270606||JSON.stringify(R.out)!==JSON.stringify(A))throw Error("raw hits");
const actual=R.out.flatMap(([p,L,, ,f0,f4])=>p%8===5&&f0?[[0,L,2]]:p%8===1&&f4>1?[[4,L,f4]]:[]);
if(String(actual)!=="0,659,2,4,316767,2")throw Error("phase filter");
const smallP=[];for(let p=3;p<500;p+=2){
 let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}if(ok)smallP.push(p);
}
for(const [a,b,k,expected] of [
 [[0,0,2,9,17,17],[51,65,75,87,95],3,[[3,4],[315,2]]],
 [[0,2,2,9,17,17],[51,65,75,87,87],7,[[15,3],[135,3]]]
]){
 const out=[];
 for(let L=k;L<=463;L+=8){
  const E=a.concat(Array(L).fill(35),b);
  function ok(t){return smallP.filter(p=>p<=E.length).every(p=>{
   const v=smallP.filter(q=>q<=L).reduce((a,q)=>a*q%p,t%p);
   return new Set(E.map((e,j)=>(e+j*v)%p)).size<p;});}
  let m=1;while(m<=4&&!ok(m))m++;
  if(m>4)throw Error("small witness");if(m>1)out.push([L,m]);
 }
 if(String(out)!==String(expected))throw Error("small tariffs");
}
```

The source-first links were [primorial guard menus](https://github.com/eliottcassidy2000/abstract-structures/commit/78e081fe86e292368a2d1ad4748fe3ec8946b494) and [small-wheel phase concurrency](https://github.com/eliottcassidy2000/abstract-structures/commit/6d7fab19cc7e3135029b03db847aaedfac8ecee5), followed by the [two-ended phase classification](https://github.com/eliottcassidy2000/math/commit/766ce78476c6f18b6bad37d5202dacc952e2acfa). Three lateral draws: [the marked Moore–Berggren–Zsigmondy chart](https://github.com/eliottcassidy2000/math/commit/91ae13fe006a95b1b2fd39ffe08d58739eddf559), [Pollock's second-versus-third digit count](https://github.com/eliottcassidy2000/math/commit/8e30c03e46acb60fd5930f57dfda12b752492f53), and [mixed-precision Roth jets](https://github.com/eliottcassidy2000/math/commit/70961b4f77bc4abf75897c7621233f2c8c43f284). They motivate preserving the eligible mark before score aggregation. The result is strictly about the wheel; no prime-occurrence claim is made.
