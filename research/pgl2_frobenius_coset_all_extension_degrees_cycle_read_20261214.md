# Read a projective Frobenius coset from the smaller field

The [F₁₆ census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) and the [quadratic even-field cycle index](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) admit an all-extension-degree formula. Over P¹(F_(s^n)), let σ denote s-th power. Every conjugacy class of the coset PGL₂(F_(s^n))σ is accounted for by an ordinary conjugacy class h of PGL₂(F_s), with probability **1/|C(h)|**. The entire cycle type follows from the **order and rational eigenline count** of h, not from enumerating any large-field projective matrices or subsets.

## The fixed-power formula

Let b be the order of h and d=gcd(a,n). The number of fixed points of the a-th power of the associated coset return is
$$
 F_h(a)=\begin{cases}
 s^d+1,& b\mid a/d,\\
 1,& b\nmid a/d\text{ and }h\text{ is nonidentity unipotent},\\
 2,& b\nmid a/d\text{ and }h\text{ is split semisimple},\\
 2\,\mathbf 1_{2\mid d},& b\nmid a/d\text{ and }h\text{ is nonsplit semisimple}.
 \end{cases}
$$
This includes odd characteristic and arbitrary n. Only divisors of nb are needed. The multiplicity of cycles of length l is l^−1 Σ_(a|l) μ(l/a)F_h(a). If these multiplicities are c_l(h), the fixed-projective-orbit generating polynomial under σ is
$$
 \sum_{[h]\subset\mathrm{PGL}_2(\mathbf F_s)}
 \frac{1}{|C(h)|}\prod_l (1+t^l)^{c_l(h)}.
$$
Consequently even if a field extension degree is composite, each fixed-subset count can be assembled entirely from the smaller-field classes and integer divisor operations. Ordinary PGL₂ orbits are counted by the same formula with subfield size s^n and n=1.

## The shared marking descends by Lang conjugation

Write the return as gσ and choose x in the algebraic closure with g=x^−1σ(x) by [Lang's theorem](https://wstein.org/papers/bib/Lang-Algebraic_Groups_Over_Finite_Fields.pdf). In coordinates y=xu, the return is σ and the old rationality condition on u becomes σ^n(y)=h y with h=σ^n(x)x^−1. Since σ^n(g)=g, h is σ-fixed. Conversely Lang for σ^n produces x for any such h. Different choices of x for a given g differ by left multiplication by a σ-fixed element; twisting g by a conjugator from PGL₂(F_(s^n)) amounts to changing x by right multiplication. Conversely two choices with the same h differ by right multiplication by an element fixed under σ^n. The twisted centralizer is carried by x-conjugation onto the σ-fixed centralizer of h. This is the relevant [Shintani correspondence](https://www.ms.u-tokyo.ac.jp/~naoki/file/shinweil.pdf) in explicit coordinates and gives the stated weights.

Now σ^a(y)=y and σ^n(y)=h y imply h^(a/d)y=y by iterating σ^n on F_(s^a). If this power is nonidentity, its fixed projective points are precisely the invariant lines of h. On those lines the original equation reduces to σ^n(y)=y, hence to lines defined over F_(s^d). The invariant-line counts give the last three cases above. If h^(a/d)=1, the equation is a cyclic projective descent with fixed field F_(s^d). To see its exact size, lift h to a matrix over F_(s^d). The (a/d)-th matrix power is scalar. Multiply the lift by a scalar from F_(s^a) whose norm cancels that scalar, possible by finite-field norm surjectivity. The resulting semilinear action has a two-dimensional descended vector space by Hilbert 90, and its fixed projective line has exactly s^d+1 points. This proves the first case. Finally the coset average gives the σ-fixed G-orbits by the same orbit-stabilizer argument as the archived census.

## A new quadratic shortcut: the first moved size

When n=2 the size-four question has a smaller model: λ in F_(s²) other than 0 and 1, modulo the six anharmonic transformations of the cross ratio. Let E_v be the number of roots of X²−X+1 in F_v (one in characteristic 3, otherwise zero or two), and let δ=1 in odd characteristic and 0 in even characteristic. The number of four-point projective classes **moved** by s-th power is exactly
$$
 \frac{s^2-4s+3\delta+2(E_{s^2}-E_s)}6 .
$$
Indeed the untwisted S₃ average counts s²−2 eligible slopes for the identity, δ for each transposition and E_(s²) for each 3-cycle. In the twisted average the identity fixes s−2 slopes. Each transposition composed with σ is a projective descent involution and fixes s+1 projective points, exactly one of them in the excluded triple, so it contributes s. A 3-cycle composed with σ squares to a 3-cycle; its only possible fixed slopes are the equianharmonic ones, and it fixes exactly the E_s of them in F_s. Subtract the two averages.

This difference is positive for **every subfield s≥5** (including s=8 and all larger even s), and zero for s=2,3,4. Thus for s≥5 the first moved size is already four; smaller sets form unique projective classes. The full coset read confirms that s=2 and s=3 move no subset classes at all, while s=4 first moves classes at size six, as in the archived exception. For example s=2,n=5 already represents a 32,736-element coset by the three cycle types over the six-element subfield group.

## Replay

The code compares the new formula with explicit coset permutations for eight pairs (s,n), including odd-characteristic cubic descent and the 32,736-element case. It also compares all subset sizes in the quadratic cases s=2,3,4.

```javascript
function verify(){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function field(p,k){
  const poly=({2:{1:[0],2:[1,1],3:[1,1,0],4:[1,1,0,0],5:[1,0,1,0,0]},3:{1:[0],2:[1,0],3:[2,2,0]}})[p][k],q=p**k;
  const digits=x=>Array.from({length:k},()=>{const d=x%p;x=Math.floor(x/p);return d;});
  const vec=Array.from({length:q},(_,x)=>digits(x)), pack=d=>d.reduceRight((s,x)=>s*p+x,0), N=x=>(x%p+p)%p;
  const mul=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>{
   const d=Array(2*k-1).fill(0);
   for(let i=0;i<k;i++)for(let j=0;j<k;j++)d[i+j]+=vec[a][i]*vec[b][j];
   for(let i=d.length-1;i>=k;i--){const v=N(d[i]);for(let j=0;j<k;j++)d[i-k+j]-=v*poly[j];}
   return pack(d.slice(0,k).map(N));
  }));
  const sub=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>pack(vec[a].map((v,i)=>N(v-vec[b][i])))));
  const pow=(x,n)=>{let v=1;for(;n;n>>=1,x=mul[x][x])if(n&1)v=mul[v][x];return v;};
  const inv=Array.from({length:q},(_,x)=>pow(x,q-2));
  return {q,mul,sub,pow,inv};
 }
 function scan(F,expo,visit){
  const {q,mul,sub,pow,inv}=F,V=Array.from({length:q+1},(_,i)=>i),fr=V.map(x=>x===q?q:pow(x,expo));
  const D=(u,v)=>u===v?0:u===q||v===q?1:sub[u][v];
  for(const a of V)for(const b of V)if(b!==a)for(const c of V)if(c!==a&&c!==b){
   const t=fr.map(x=>x===a?q:mul[mul[D(x,b)][D(c,a)]][inv[mul[D(x,a)][D(c,b)]]]);
   let A=Array(q+2).fill(0),seen=Array(q+1).fill(false);
   for(let x=0;x<=q;x++)if(!seen[x]){let n=0,u=x;do{seen[u]=true;u=t[u];n++;}while(u!==x);A[n]++;}
   visit(A);
  }
 }
 function key(A){return A.map((v,j)=>v?j+":"+v:"").filter(Boolean).join(",");}
 function order(A){return A.reduce((s,v,j)=>v?s*j/gcd(s,j):s,1);}
 let totals=[];
 for(const [p,k,n] of [[2,1,1],[2,1,2],[2,1,3],[2,1,4],[2,1,5],[2,2,2],[3,1,2],[3,1,3]]){
  const s=p**k,L=field(p,k),U=field(p,k*n),q=U.q;
  const expected=new Map(),actual=new Map();
  const add=(T,K,v=1)=>T.set(K,(T.get(K)||0)+v);
  scan(L,1,A=>{
   const h=order(A),B=Array(q+2).fill(0),u=n*h;
   for(let a=1;a<=u;a++)if(u%a===0){
    const d=gcd(a,n);let count=(a/d)%h===0?s**d+1:A[1]||(d%2===0?2:0);
    for(let j=1;j<a;j++)if(a%j===0)count-=j*(B[j]||0);
    if(count<0||count%a||a>q+1&&count)throw Error("cycle inversion");
    if(a<=q+1)B[a]=count/a;
   }
   add(expected,key(B),q*(q*q-1)/(s*(s*s-1)));
  });
  scan(U,s,A=>add(actual,key(A)));
  if(expected.size!==actual.size||[...actual].some(([k,v])=>expected.get(k)!==v))throw Error("census");
  let d=[];
  if(n===2){
   function orbit(poly){const out=Array(q+2).fill(0);for(const [k,v] of poly){
    const P=Array(q+2).fill(0);P[0]=1;
    for(const x of k.split(",").filter(Boolean)){const [j,m]=x.split(":").map(Number);for(let i=0;i<m;i++)for(let b=q+1;b>=j;b--)P[b]+=P[b-j];}
    for(let j=0;j<=q+1;j++)out[j]+=P[j]*v;
   } return out.map(x=>x/(q*(q*q-1)));}
   const ordinary=new Map();scan(U,1,A=>add(ordinary,key(A)));
   d=orbit(ordinary).map((v,i)=>v-orbit(actual)[i]);
  }
  totals.push([s,n,q*(q*q-1),actual.size,d]);
 }
 return totals;
}
console.log(verify());
```

## Pure Frobenius dominance at fixed extension degree

For fixed n≥2 as s grows, put N=s^n+1 and let c_σ be the number of cycles of pure Frobenius. Among projective classes of all subsets, the fraction fixed by σ is asymptotic to
$$
\frac{|\operatorname{PGL}_2(\mathbf F_{s^n})|}{|\operatorname{PGL}_2(\mathbf F_s)|}\,2^{c_\sigma-N}.
$$
At the middle size floor(N/2) the same equivalent acquires a factor **1/√n**. This extends the independently obtained [quadratic even-field asymptotic](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md).

For a nonidentity norm h of order b≥2, the fixed-power formula bounds every nonfinal power in a full nb-step average by s^(n/2)+1 (if n divides the power, it fixes at most two points until the final one). Thus it has at most N/(nb)+O(s^(n/2)) cycles. Pure Frobenius has N/n+O(s^(n/2)) cycles, so all other terms lose exponentially at the all-size count and at its middle coefficient. Ordinary averaging is likewise led by the identity, since any other projectivity fixes at most two points and has at most (N+2)/2 cycles.

For the middle coefficient of the pure term, give each cycle an independent fair inclusion bit. The contribution from length-n cycles is n times a binomial with M=N/n+O(s^(n/2)) trials. The remaining cycle contribution T has variance O_n(s^(n/2)); with probability tending to one, |T−E T|=o(√N). It is asymptotically uniform modulo n because the s+1 singleton bits alone have that property: each nontrivial Fourier coefficient of their modular sum decays geometrically in s. On the appropriate residue and central event, the binomial local estimate is uniformly √(2/(π M))(1+o(1)); the exceptional event is negligible because the same binomial's largest point probability is O(1/√M). Thus the middle probability is asymptotic to n^−1√(2/(π M))=√(2/(π nN)), whereas the untwisted identity gives √(2/(π N)).

More generally at any fixed interior density α, the fixed fraction has logarithm −(1−1/n)N H(α)+o(N), using natural logs. Pure Frobenius gives its coefficient exponent N H(α)/n+o(N); the singleton terms can handle the target residue modulo n, and all short cycles occupy only o(N) sites. For nonidentity norms of bounded order b, the same argument for an upper bound uses length nb cycles, since the number of short cycles is O(s^(n/2)): each short cycle contributes at least nb/2 to the sum of fixed-point counts over the nonfinal powers. The resulting exponent is at most N H(α)/(nb)+o(N). Norm orders beyond a sufficiently large fixed bound are handled by their all-size cycle bound, which is smaller than the pure coefficient exponent. This proves the interior statement without a congruence hypothesis on the selected size.
