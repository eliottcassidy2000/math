# When two coprime Frobenius axes can share an affine line

A universal criterion for the supplied rank-three grid (1,u,v), where u,v have exact coprime degrees m,n over F_p. This extends [the fixed-packet grid and 3-by-4 ratio exclusion](https://github.com/eliottcassidy2000/math/blob/2689a83306b8571e1bc69fb45874bce01a980039/research/project11_coprime_frobenius_grid_exact_erasure_and_affine_ratio_test.md). "Universal" quantifies over normalized model packets, not over auxiliary polynomials in the released proof.

For one axis of length m, fix distinct nonzero offsets a,b modulo m and a candidate ratio c in F_p minus {0,1}. Define
```
D = gcd(T^m − 1, (1−c)+cT^a−T^b) in F_p[T].
```
There is an element of **exact degree m** whose three indicated conjugates have ratio c if and only if D does not divide T^d−1 for any proper divisor d of m. It suffices to check the maximal proper divisors. No squarefree simplification is allowed if p divides m.

**Proof.** A normal basis makes F_(p^m) the cyclic F_p[T]-module F_p[T]/(T^m−1), with T acting by Frobenius. The ratio equation is ((1−c)+cT^a−T^b)u=0 in this module. Its kernel has generator (T^m−1)/D and annihilator D; this generator itself has that annihilator. It has period m precisely under the stated divisor test. Every other element in the kernel has annihilator dividing D, so it has period at most the generator's period. The denominator in the ratio is nonzero because a is nonzero modulo the exact period. Starting at a phase other than zero merely conjugates the generator.

The axes are linearly disjoint; their intersection is F_p. Thus a non-axis collinear triple is possible in some exact-degree packet iff a common c passes the two divisor tests, with independently chosen offsets on the axes. This yields a finite coefficient-only test for when the published bipartite flow rule is universally exact: no common c means the flow criterion works for every packet; a common c gives an immediate failure on the three supplied off-axis points with no erasures. It is polynomial in the numeric parameters p,m,n, not claimed polynomial in their bit lengths. For multiple sites on one mixed line, replace the single trinomial by all the trinomials for the additional sites and use their joint gcd. The same proof gives an exact criterion for any marked mixed-line pattern whose parameters are distinct in F_p. The test does not certify the given source-selected packet is the constructed one.

## Concrete consequences

* If m is prime, m≠p, m>2, and p is primitive mod m, then the nontrivial factor of T^m−1 is the irreducible Φ_m. Reduce offsets to 1,…,m−1. The trinomial cannot be a scalar multiple of Φ_m for m>3 (the support is too small). At m=3 and p primitive mod 3 it cannot be a multiple either: the coefficient sum would be 3 times the scalar, which is nonzero. So that axis rules out every mixed triple and the ordinary flow rule applies. For m=2 there are not three distinct addresses.
* In characteristic 5 the 4-by-5 grid has an explicit counterexample. On the degree-four axis choose Frobenius eigenvector u≠0 with eigenvalue 2 in F_5 (normal basis guarantees one); u,2u,2^3 u have ratio 2. On the degree-five axis choose v with v^5=v+1 via the cyclic module (or use X^5−X−1); v,v+1,v+2 have ratio 2. The addresses (0,0),(1,1),(3,2) are on a non-axis line. Buying just these three reads passes the row and column cap for f=0 but does not recover rank three. The ratio uses a repeated root at 1 on the degree-five axis and a nontrivial root on the degree-four axis. Their matching is a genuine tame/wild interaction within the model.
* Riemann's [Fano omission comparison](https://github.com/eliottcassidy2000/math/blob/6e71d89f694fe2920fe5c4d7d48236d21f09b368/research/project11_degree7_three_omissions_partial_descent_exact_census.md) likewise requires actual coefficient ratios, not rank. Its ratios belong to a dual kernel in degree seven, whereas the shared scalar here is a cross-field ratio over F_p. The exact module test here is not a theorem about the Fano census, Witt digit omission, or a common integral pivot.

## Replay

The module calculation below is checked independently by enumerating all exact-period cyclic coordinate vectors in 22 small fields (11,776 vectors) and comparing the realizable ratio sets. The primitive-root exclusion above is proved for all allowed primes, independently of this replay.

```js
function table(p,m){
 const mod=x=>((x%p)+p)%p;
 const trim=a=>{while(a.length && !a.at(-1))a.pop();return a};
 const inv=x=>{for(let y=1;y<p;y++)if(mod(x*y)===1)return y;throw Error('inverse')};
 const rem=(a,b)=>{a=a.slice();let u=inv(b.at(-1));while(a.length>=b.length){let j=a.length-b.length,q=mod(a.at(-1)*u);for(let i=0;i<b.length;i++)a[i+j]=mod(a[i+j]-q*b[i]);trim(a)}return a};
 const gcd=(a,b)=>{while(b.length)[a,b]=[b,rem(a,b)];return a};
 const xp=k=>{let a=Array(k+1).fill(0);a[k]=1;a[0]=mod(a[0]-1);return trim(a)};
 const small=Array.from({length:m-1},(_,i)=>i+1).filter(i=>m%i===0);
 const out=new Map;
 for(let c=2;c<p;c++)for(let a=1;a<m;a++)for(let b=1;b<m;b++)if(a!==b){
  let q=Array(Math.max(a,b)+1).fill(0);q[0]=mod(1-c);q[a]=c;q[b]=p-1;
  const d=gcd(xp(m),q);
  if(small.every(k=>rem(xp(k),d).length)) {if(!out.has(c))out.set(c,[a,b]);}
 }
 return out;
}

function direct(p,m) {
 const out=new Set;let exact=0;
 for(let n=0;n<p**m;n++){
  let x=n,v=[];for(let i=0;i<m;i++){v.push(x%p);x=Math.floor(x/p);}
  const eq=k=>v.every((t,i)=>t===v[(i+k)%m]);
  if(Array.from({length:m-1},(_,i)=>i+1).some(eq))continue;
  exact++;
  for(let c=2;c<p;c++)if(!out.has(c))
    outer:for(let a=1;a<m;a++)for(let b=1;b<m;b++)if(a!==b&&v.every((t,i)=>((1-c)*t+c*v[(i+a)%m]-v[(i+b)%m])%p===0)){out.add(c);break outer;}
 }
 return [out,exact];
}

let checks=0,total=0;
for(const [p,max] of [[2,10],[3,7],[5,5],[7,4]])for(let m=2;m<=max;m++){
  const [a,n]=direct(p,m),b=table(p,m);
  if(a.size!==b.size||[...a].some(c=>!b.has(c)))throw Error([p,m]);
  total+=n;checks++;
}
if(checks!==22||total!==11776)throw Error("census");
if(!table(5,4).has(2)||!table(5,5).has(2))throw Error("missing witness");
console.log({checks,total});
```
