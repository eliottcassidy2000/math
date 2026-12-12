# Complement pairing has a sharp cost on the 55-contact joint apex read

[The joint Hamilton observer](https://github.com/eliottcassidy2000/math/blob/793f0b67e457c99108ee47f0649742113e30fa09/05-knowledge/results/lagrange_apex_cross_moment_mask_banks_20261212.md) preserves the fair one-apex means and every mixed second moment on named cores. [Hadamard independently shortened Kerdock](https://github.com/eliottcassidy2000/math/commit/f4f9da994edb7de3412f05ee96fc5fb8ab25314f) to get 2,048 masks on either Fibonacci wing. Here is an explicit two-line field recipe, its direct moment proof, and a bound on how much of the physical complement involution any such small bank can preserve.

## A complement-paired bank is exactly a smaller orthogonal array

Let X be an equal-weight bank of distinct n-contact sign masks that passes the joint observer (n≥4). Its even moments on distinct indices of sizes two and four vanish. If X is closed under physical complementation x↦−x, odd moments vanish as well. Choose one representative per pair with contact 0 positive. On that representative, write y_i=x_0 x_i for the other n−1 contacts. For a set of at most four other coordinates, its y-product averages to the x-product of the same coordinates if the size is even, and of those coordinates plus 0 otherwise. In both cases a nonempty product has zero mean. Thus the representatives are exactly a binary strength-four orthogonal array on n−1 contacts. The converse holds by adjoining the anchor +1 and completing each row with its negative.

Equivalently the functions 1 and x_i x_j are orthonormal and unchanged by complement, so even without full pairing the number of distinct rows **modulo complementation** is at least 1+binom(n,2). If N is the labeled bank size and c the number of complete complementary pairs, then c≤N−1−binom(n,2). There is a stronger local bound. Let v(x) be the vector of the R=1+binom(n,2) even features evaluated at x, so ||v(x)||²=R and the average of v(x)v(x)ᵀ is I. If x and −x both appear, projecting the average onto v(x)/√R gives 1≥2R/N: the pair alone contributes 2R/N and all other terms are nonnegative. In particular:

- At n=55 any 2,048-mask bank has **no complementary pair at all**, since 2R=2,972. This is necessary, not an artifact of the construction.
- A fully paired 55-contact bank needs at least 2(1+binom(55,2))=2,972 rows; the 16-divisibility test strengthens this to 2,976.
- At power-of-two sizes the exact cost at 55 contacts is therefore **2,048 without the physical involution and 4,096 with it**, by the construction below. This is not the unrestricted exact minimum over all sizes.

## Explicit shortened Kerdock bank

Use the standard [Calderbank–Cameron–Kantor–Seidel quadratic forms, Example 9.2](https://darkwing.uoregon.edu/~kantor/PAPERS/Z4.pdf#page=31). Let V=F₃₂⊕F₂, with trace Tr:F₃₂→F₂ and bilinear pairing ⟨(x,α),(y,β)⟩=Tr(xy)+αβ. For a∈F₃₂ define

    M_a(x,α)=(a²x+a Tr(ax)+αa, Tr(ax)),    B_a(u,v)=⟨M_a(u),v⟩.

The trace identity Tr(z²)=Tr(z) gives B_a(u,u)=0. For a≠b, put d=a+b. If (M_a+M_b)(x,α)=0 then Tr(dx)=0 and, with t=Tr(ax)=Tr(bx), the first component gives dx=t+α∈F₂. Since Tr(1)=1, dx=0, so x=α=0. Thus the differences are nonsingular. For fixed nonzero u the 32 forms B_a(u,·) are all distinct and exhaust the linear forms vanishing at u. In particular B_a(u,v) is balanced in a for every v outside {0,u}.

Choose a quadratic form Q_a with this polarization and Q_a(0)=0. Take the 2,048 masks Q_a(v)+ℓ(v) in bit notation, with a arbitrary and ℓ any of 64 binary linear forms. Use distinct nonzero labels v for the columns. For a product on at most four labels, summation over ℓ cancels unless the sum of the labels is zero. Three distinct labels summing to zero reduce the exponent from Q_a to B_a(v_1,v_2). Four such labels give B_a(v_1+v_2,v_1+v_3). In both cases the two arguments are independent, so summation over a cancels. A one- or two-label zero sum is impossible. Thus every named sign product of sizes one through four vanishes.

The replay uses x⁵+x²+1 for F₃₂, takes the first 34,55 or 63 nonzero binary addresses, and checks all 2,048 projected masks are distinct for each. It also checks that **none** has its complement in the same bank. For a complementary bank on 55 contacts one can take the 54-column version and add the anchor and all negatives as above. This retains the full joint apex read, not merely the mean, and does not itself prove the Chan–Pak inequality.

## Replay

```js
function bank(n){
 const p=x=>{let z=0;while(x){z^=1;x&=x-1;}return z;};
 function mul(a,b){let s=0;while(b){if(b&1)s^=a;a<<=1;if(a&32)a^=37;b>>=1;}return s;}
 const tr=x=>{let y=x;for(let i=1;i<5;i++){x=mul(x,x);y^=x;}if(y>1)throw Error("trace");return y;};
 const M=(a,u)=>{const x=u&31,t=u>>5,b=tr(mul(a,x));
  return (mul(mul(a,a),x)^((t^b)?a:0))|(b<<5);};
 const B=(a,u,v)=>tr(mul(M(a,u)&31,v&31))^((M(a,u)>>5)*(v>>5));
 const cnt=(u,v)=>Array.from({length:32},(_,a)=>B(a,u,v)).reduce((a,b)=>a+b,0);
 let checked=0;
 for(let u=1;u<64;u++)for(let v=1;v<64;v++)if(u!==v){
  if(cnt(u,v)!==16)throw Error("polar balance");checked++;
 }
 function Q(a,x){let s=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
  if((x>>i&1)&&(x>>j&1))s^=B(a,1<<i,1<<j);return s;}
 const L=Array.from({length:n},(_,i)=>i+1),rows=new Set;
 const list=[];
 for(let a=0;a<32;a++){
  const U=L.map(x=>Q(a,x));
  for(let w=0;w<64;w++){
   const z=L.map((x,i)=>U[i]^p(x&w)).join("");
   rows.add(z);list.push(z);
  }
 }
 let paired=0;for(const z of rows)if(rows.has([...z].map(c=>c==="1"?"0":"1").join("")))paired++;
 return {n,rows:rows.size,checked,paired};
}
const z=[34,54,55,63].map(bank);
if(z.some(x=>x.rows!==2048||x.checked!==3906)||z.some(x=>x.paired!==0))throw Error(JSON.stringify(z));
console.log(z);

```

## A necessary distance band, not just a complement test

For two distinct masks x,y with ordinary sign correlation ρ=Σ x_i y_i, the Gram entry in the even features is

    v(x)·v(y) = (ρ² − n + 2)/2.

The contribution of these two rows to the full average is positive semidefinitely bounded by I. Its largest eigenvalue is the larger eigenvalue of the two-row Gram divided by N; hence R + |(ρ²−n+2)/2| ≤ N. At n=55, N=2,048 this forces |ρ|≤33 (distances 11 through 44); at N=1,600 it would force |ρ|≤15 (distances 20 through 35). This band applies even to biased joint-moment banks since it uses only their even reads. It complements [Euler's separate quartic global bounds](https://github.com/eliottcassidy2000/math/commit/7a483bbef253ebbdb67dfaa9be49f19301e3efd2) rather than proving existence at 1,600.
