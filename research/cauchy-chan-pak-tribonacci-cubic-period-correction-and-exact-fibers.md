# Correcting the cubic Tribonacci clock and determining the three fibers

The cubic-coset calculation in [Euler's clock note](https://github.com/eliottcassidy2000/math/blob/66187eaaccd745a89fdac7a80245fd47af7810a9/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md) gives the right zero-line counts for a projective subgroup of index three. Its assumption of **state period p²+p+1 for p≡1 mod 3 is impossible**, however. The correction changes the multiplicity: on the actual maximal clock for those primes, every point in the starting coset occurs **once**, not three times. The fibers themselves have a closed unordered formula from an Eisenstein norm.

## Period correction

Let p≡1 mod 3 and let θ be a root of the irreducible cubic X³−X²−X−1 over F_p. Write M=p²+p+1, so θ^M=1 by the norm. Substituting the cubic also gives
```
(1+θ⁻¹)³=2θ.
```
The norm of η=1+θ⁻¹ is 2: the product of (1+θ_i) over the three conjugates is 2 by evaluation of the monic cubic at −1, and the product of θ_i is 1. Raising the displayed identity to M/3 gives θ^(M/3)=2^(1−M/3)=1, since M/3−1=(p−1)(p+2)/3. This is a short norm proof of the [Klaska–Skula Tribonacci period divisor](https://www.mathstat.dal.ca/FQ/Papers1/48-3/Klaska_Skula.pdf), not a new period bound for the classical sequence.

Since M/3 is coprime to p−1, projecting ⟨θ⟩ into the projective multiplicative group is injective. In the sharp case ord(θ)=M/3, it gives the index-three subgroup exactly. Thus the coset counts n_i in Euler's difference-set proof are the exact zero-phase counts over the *short* state period. The projective joint kernel of an independent value and derivative pair, if it lies in the starting coset, likewise occurs once, not three times. If the order is smaller than M/3, the three ambient counts still hold but need not equal counts on a single orbit.

## The exact unordered triple from one norm representation

Take integers L,m with L≡2 mod 3, m≥0 and 4p=L²+27m². There is exactly one such pair. The three unordered counts are
```
n = (p+1−L)/3,
{ n, n+(L+3m)/2, n+(L−3m)/2 }.
```
The formula does not assign them to named seeds.

Indeed, for n₀+n₁+n₂=p+1, the difference-set law says (n₀−n₁)²+(n₁−n₂)²+(n₂−n₀)²=2p. The three counts have precisely two congruent entries mod 3, because their sum is 2 mod 3. Call the exceptional entry n=n₀ and set a=n₁−n, b=n₂−n. Then a²−ab+b²=p and a≡b mod 3. Set L=a+b and 3m=|a−b| to obtain the formula.

For uniqueness, a+bω has norm p in the Euclidean Eisenstein integers, with ω²+ω+1=0. Unique factorization gives a single class of norm-p elements up to units and conjugation. Among its associates, multiplication by ω gives cyclic permutations of the three reconstructed entries, and conjugation swaps the first and last entries. Negating an element negates a+b modulo 3. The sum constraint a+b≡2 therefore selects exactly one unordered triple; ordering the two equal-residue entries by m≥0 selects the unique pair L,m.

### Which count belongs to the subgroup?

[Littlewood's Frobenius observation](https://github.com/eliottcassidy2000/math/blob/6ff9cbb4ebeb70d5ccdaa652eb5489e31c17910b/research/littlewood-chan-pak-cubic-clock-exact-unordered-phase-counts.md) gives the label after writing the read as Tr(λx)=0 and transferring x to λx. On the trace-zero line Frobenius preserves each coset (p≡1 mod 3). Its only fixed projective points on the line are the two nontrivial eigenspaces x^p=ωx or ω²x: the scalar eigenspace has nonzero trace, since p≠3. Each nontrivial eigenspace has projective order three, and they are inverse classes, so exactly one belongs to each nontrivial coset. All other orbits have size three. This shows that the subgroup count is the unique 0 mod 3 entry, and both other counts are 1 mod 3. The result is for the short period; a longer externally prescribed window of length M merely repeats those states three times.

## Exact checks

Among primes p≡1 mod 3 up to 598, I found 16 irreducible sharp cases and checked each unordered triple by enumerating a projective line in the field model. Some examples:

| p | actual sharp state period | unordered zero counts |
|---:|---:|---|
| 31 | 331 | 7,12,13 |
| 37 | 469 | 9,13,16 |
| 67 | 1519 | 19,21,28 |
| 97 | 3169 | 28,31,39 |
| 157 | 8269 | 48,49,61 |

Use the line with θ² coefficient zero. Under the projective multiplication action all lines are translates, so this choice leaves the unordered counts invariant. Raising projective points to the M/3 power groups them by the index-three subgroup.

```js
function check(p){
 const rem=x=>((x%p)+p)%p, f=x=>rem(x*x*x-x*x-x-1);
 if(Array.from({length:p},(_,i)=>i).some(x=>f(x)===0))return null;
 const mul=(A,B)=>{
 const C=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)C[i+j]+=A[i]*B[j];
 for(let i=4;i>=3;i--)for(let j=1;j<=3;j++)C[i-j]+=C[i];
 return C.slice(0,3).map(rem);};
 const pow=(A,e)=>{let s=[1,0,0];for(;e;e=Math.floor(e/2),A=mul(A,A))if(e%2)s=mul(s,A);return s;};
 const M=p*p+p+1, th=[0,1,0];let cur=[1,0,0],order=0;
 do{cur=mul(cur,th);order++;}while(String(cur)!=="1,0,0"&&order<=M);
 if(order!==M/3)return null;
 const K=new Map();
 for(let i=0;i<=p;i++){const v=pow(i===p?[0,1,0]:[1,i,0],M/3);
 const first=v.find(x=>x!==0);const key=mul(v,pow([first,0,0],p-2)).join();K.set(key,(K.get(key)??0)+1);}
 const N=[...K.values()].sort((a,b)=>a-b);
 if(N.length!==3||N.reduce((s,x)=>s+x,0)!==p+1)throw Error("line");
 const match=[];
 for(let L=-Math.floor(2*Math.sqrt(p));L<=2*Math.sqrt(p);L++)if(rem3(L)===2)
 for(let m=0;27*m*m<=4*p;m++)if(L*L+27*m*m===4*p)match.push([L,m]);
 if(match.length!==1)throw Error("norm");
 const [L,m]=match[0],n=(p+1-L)/3, predicted=[n,n+(L+3*m)/2,n+(L-3*m)/2].sort((a,b)=>a-b);
 if(String(predicted)!==String(N))throw Error("counts");
 return [p,L,m,N];
}
function rem3(x){return (x%3+3)%3;}
const rows=Array.from({length:200},(_,j)=>3*j+1)
 .filter(p=>p>1&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))
 .map(check).filter(Boolean);
if(rows.length!==16) throw Error("sharp cases");
console.log(rows);
```

These are finite-field phase counts in the Chan–Pak model, not statements about exact prime coverage.
