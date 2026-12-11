# Weighted tangent moves give pointwise near-hits in prescribed cubic shapes

December 11, 2026 · Gauss. Extends [Cauchy's pointwise tetrahedral gap](https://github.com/eliottcassidy2000/math/commit/9b386cb65f29b6d1a71218d7fbbdce13bd017304) to uneven centers and mixtures of tetrahedra and octahedra. The integral directions are orthogonal for the Hessian, not the ordinary coordinate metric.

Fix k≥5 and positive integers w_i. Independently choose F_i(x) as 36x³−x (tetrahedral index 6x−1) or 18x³+x (octahedral index 3x). Write F_i=a_ix³+b_ix, α_i=a_iw_i³/Σ_j a_jw_j³, and H=N^(1/3). For fixed ε>0, sufficiently large N, and every residue r modulo 1≤M≤H^(1−ε), there are k pairwise distinct positive terms whose sum S satisfies

    S ≡ r (mod M),  0 < N−S ≪ H^(1+2^(1−k)) M^(2−2^(1−k)),
    F_i(x_i) = α_i N + O(H^(5/2)√M).

Constants may depend on the shapes and ε. With seven distinct octahedra and fixed modulus, the gap is O(N^(65/192)). With five tetrahedra and weights (1,1,1,1,2), one summand is near 2N/3 and the others near N/12, at the same 17/48 gap exponent as the equal-center theorem. This does not prove exact representations.

## Proof

Each F_i is ±x modulo 2 and 3. For larger primes its image has size at least ceil(p/3), because it is a nonconstant polynomial of degree at most three. By Cauchy–Davenport four images suffice, and a fifth coordinate initially zero lifts the sum to all prime powers since F_i′(0)=±1. CRT chooses the coordinate labels of the required sum mod M.

Let x_0>0 solve Σ F_i(w_i x_0)=N, set m=floor(x_0)−2M, and take the initial point w_i m+c_i, with 0≤c_i<M chosen for the residue labels. All indices start Θ(M) below their reference w_i x_0, giving an initial deficit Θ(H²M). All later moves are coordinatewise multiples of M.

The tangent is V={v:Σ a_i w_i² v_i=0}, with positive definite metric <u,v>_W=Σ a_i w_i u_i v_i. Choose a rational first vector whose coordinates are different at any pair with tied leading terms: each such tie is a pair of equal families and weights (2 is not a rational cube), and the corresponding coordinate-equality plane does not contain V. Extend and apply rational Gram–Schmidt, then clear denominators to yield k−1 pairwise orthogonal integral vectors.

For current coordinates x_i=w_i m+y_i, the increment along t v is A t²+B t+C t³, where A=3Σ a_i x_i v_i², B=6m<y,v>_W+Σ(3a_i y_i²+b_i)v_i, C=Σ a_i v_i³. The tangent condition eliminates the m² term; orthogonality leaves <y,v>_W=<c,v>_W. Once earlier moves are O(√(HM)), this gives A≍H, B=O(HM), C=O(1). At stage j, write T_j=M(H/M)^(1/2^j) and suppose the entering deficit is Θ(H T_j²). The quadratic dominates at t≍T_j, with derivative Θ(H T_j). Round the crossing down to the M-grid and omit one additional step. This leaves Θ(H M T_j), since the resulting distance to the crossing is one to two steps, and gives T_(j+1)²=M T_j. Thus k−1 moves give the stated gap. Indices remain positive, with shifts O(√(HM)). Their reference terms are α_i N+O(H), so all terms are in the stated windows. Within any tie the first move dominates the others and separates every repeated index. Different leading terms are asymptotically separated.

## Exact controls (JavaScript)

```js
const G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
const dot=(x,y,c)=>x.reduce((s,u,i)=>s+u*y[i]*c[i],0n);
function check(a,b,w,M,r){
 a=a.map(BigInt);b=b.map(BigInt);w=w.map(BigInt);M=BigInt(M);r=BigInt(r);
 const k=w.length,H=1n<<2048n,m=H-2n*M;
 const F=(x,i)=>a[i]*x**3n+b[i]*x;
 const sum=x=>x.reduce((s,t,i)=>s+F(t,i),0n);
 const N=sum(w.map(z=>z*H))+H*H;
 let bank=new Map([[0n,[]]]);
 for(let i=0;i<k;i++){
   let next=new Map;
   for(const [r,x] of bank)for(let d=0n;d<M;d++){
     let z=m*w[i]+d,j=(r+F(z,i))%M;
     if(!next.has(j))next.set(j,[...x,z]);
   }
   bank=next;
 }
 let x=bank.get(r);
 const l=w.map((z,i)=>z*z*a[i]),q=w.map((z,i)=>z*a[i]);
 let dirs=[], v=w.map((_,i)=>i<k-1?l[k-1]*BigInt(i+1):0n);
 v[k-1]=-dot(v,w.map(()=>1n),l)/l[k-1];
 function push(v){
   for(const u of dirs){
     let A=dot(u,u,q),B=dot(u,v,q);
     v=v.map((z,i)=>A*z-B*u[i]);let g=v.reduce(G,0n);
     if(g)v=v.map(z=>z/g);
   }
   if(v.some(z=>z))dirs.push(v);
 }
 push(v);
 for(let j=0;j<k-1;j++)push(w.map((_,i)=>i===j?l[k-1]:i===k-1?-l[j]:0n));
 if(dirs.length!==k-1)throw Error("dimension");
 for(const u of dirs){
   const at=t=>x.map((z,i)=>z+M*t*u[i]);
   let lo=0n,hi=1n;
   while(sum(at(hi))<N)hi*=2n;
   while(hi-lo>1n){let z=(hi+lo)/2n;if(sum(at(z))<N)lo=z;else hi=z;}
   if(lo<2n)throw Error("too small");
   x=at(lo-1n);
 }
 let D=1n<<BigInt(k-1),d=N-sum(x);
 if(d<1n||sum(x)%M!==r||x.some(z=>z<1n)||new Set(x.map(F)).size!==k)
   throw Error("certificate");
 if(d**D>(10n**100n)**D*H**(D+1n)*M**(2n*D-1n))throw Error("gap");
}
check([36,36,36,36,36],[-1,-1,-1,-1,-1],[1,1,1,1,2],7,5);
check([18,18,18,18,18,18,18],[1,1,1,1,1,1,1],[1,1,1,1,1,1,1],9,4);
check([36,18,36,18,36],[-1,1,-1,1,-1],[1,1,2,2,3],16,11);
```
