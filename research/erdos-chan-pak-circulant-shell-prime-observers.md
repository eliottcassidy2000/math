# The cyclic five-tournament forces a factor of five, but cyclic seven does not

Status: PROVED substitution and finite-exact shell coefficients. Not a solution of Chan–Pak. This extends the [factor-three outer return](erdos-chan-pak-outer-return-mod-three-prime-obstruction.md) and the [ordered-cover observer](hardy-chan-pak-middle-path-cover-observer-dictionary.md) to other shells.

Replace one vertex of the cyclic tournament on five vertices (differences +1,+2) by any nonempty tournament T. Each remaining vertex sees all of T as it saw the replaced vertex. Write P_T(k) for the ordered k-path-cover count, allowing empty paths. The **full** Hamilton count is
```
-5 P_T(1) + 7 P_T(2) + 2 P_T(3).
```
When T has odd order it is divisible by 5. In fact, dividing the count by 5 gives P_T(2)−P_T(1)+2P'_T(2) modulo 5. No prime is possible in this family: the nonnegative formula below gives at least 15. By contrast, **no cyclic seven-tournament** forces 7 on every odd core. A transitive triple already gives 2125 or 2241, neither a multiple of 7.

## Shell coefficient rule and prime test

Fix any marked shell S with at least two vertices. For each permutation of its other vertices, there are gaps between adjacent vertices plus the two exterior gaps. A gap allows a run from T if the preceding vertex points to the mark and the mark points to the succeeding vertex, omitting the nonexistent condition at an exterior end. An interior gap whose original arc points the wrong way requires such a run; if that run is not allowed the permutation contributes nothing. Otherwise an available gap can be populated or left empty. If there are r required and s optional gaps, the contribution to the generating polynomial is z^r(1+z)^s. Sum over permutations to obtain coefficients c_j. A choice of j populated gaps is filled by an ordered j-path cover with no empty paths. By inclusion–exclusion that count is Σ_i (−1)^(j−i) binom(j,i) P_T(i). Thus the shell has a computable integer weight vector w with output Σ_i w_i P_T(i).

For an odd prime p, fold w by reducing its indices mod p to get weights ~w_r. The shell forces p for **every odd core** iff ~w_r=~w_(−r) for each nonzero residue r. Sufficiency follows because the odd-cycle expansion makes P_T an odd integer polynomial for odd T. Necessity needs only transitive odd cores: their polynomials are k^d for positive odd d. These span the odd functions on F_p (interpolate a function and take its odd part); symmetry of the weights is exactly the vanishing condition. This is a criterion for the congruence across all cores, not an exact-count or primality theorem for other shells.

For cyclic five, c=(5,15,13,2) and w=(1,−5,7,2), omitting trailing zeros. The constant-slot term is P_T(0)=0. The two weights at indices 2 and 3 match modulo 5. Taylor expansion P_T(3)=P_T(−2+5) ≡−P_T(2)+5P'_T(2) modulo 25 gives the quotient formula. The c_1 term in the no-empty formula already contributes 15h(T)≥15. For cyclic seven, enumerate the eight skew masks by choosing one direction from each of ±1,±2,±3. The transitive triple gives the two counts above.

## Exact replay (Node)

```js
function coeff(p,S){
 const c=Array(p+1).fill(0n),L=[];
 const dir=(u,v)=>S.includes((v-u+p)%p);
 function rec(m){
  if(L.length===p-1){
   let k=0,o=+dir(0,L[0]) + +dir(L.at(-1),0);
   for(let j=1;j<L.length;j++){
    const [x,y]=L.slice(j-1,j+1),a=dir(x,y),b=dir(x,0)&&dir(0,y);
    if(!a&&!b)return;
    if(!a)k++;else if(b)o++;
   }
   let bin=1n;for(let r=0;r<=o;r++){c[k+r]+=bin;bin=bin*BigInt(o-r)/BigInt(r+1);}
   return;
  }
  for(let i=1;i<p;i++)if(!(m>>i&1)){L.push(i);rec(m|1<<i);L.pop();}
 }
 rec(0);return c;
}
function weights(c){
 const a=Array(c.length).fill(0n);
 for(let k=0;k<c.length;k++){let b=1n;for(let j=0;j<=k;j++){a[k-j]+=((j&1)?-b:b)*c[k];b=b*BigInt(k-j)/BigInt(j+1);}}
 return a;
}
if(String(weights(coeff(5,[1,2])))!=="1,-5,7,2,0,0")throw Error("five");
const got=new Set();
for(let z=0;z<8;z++){const S=[1,2,3].map((x,i)=>(z>>i&1)?7-x:x); const a=weights(coeff(7,S));
 got.add(String(a.reduce((f,x,k)=>f+x*BigInt(k)**3n,0n)));
}
if(String([...got].sort())!=="2125,2241")throw Error("seven");

```
