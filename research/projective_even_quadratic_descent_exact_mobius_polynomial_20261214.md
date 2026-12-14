# An exact chart-obstruction polynomial in every even quadratic field

This turns the [translated-coset upper bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md) and the [two-cycle asymptotic](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md) into an exact formula at every size. The method is the additive-period version of the [full binary tower argument](https://github.com/eliottcassidy2000/math/blob/921b629fb68b5eddf6bb1f6f1be1f09ef4cd7162/research/projective_frobenius_nonsplit_binary_tower_exact_profile_20261214.md).

Let s=2^e, K=F_(s²), σ(x)=x^s. A projective subset class is obstructed if it is fixed by σ as a class but has no σ-fixed representative under PGL₂(K). Let C_k be the number of obstructed classes at size 4k; the same count holds at size 4k+1, and all other sizes have zero count. With X a variable marking four points and Gaussian binomial [a choose b]_2, define

    F_0(X) = (1+X)^(s²/4),
    F_d(X) = (1+X^(2^(d−1)))^(s/2)
             (1+X^(2^d))^((s²/2^(d+1)−s/2)/2),       1≤d≤e,
    alpha_d = (−1)^d product_(i=1)^(d−1)(2^i−1).

Then the exact polynomial is

    sum_k C_k X^k = (F_0 + sum_(d=1)^e 2^(e−d) [e−1 choose d−1]_2 alpha_d F_d)/s.

In particular C_0=C_1=0 and C_2=s²(s−2)/32. For s≥4 the first obstruction sizes are **eight and nine**, with exact counts 1 over F16, 12 over F64, and 112 over F256, per size. Over F64 the count at size 32 or 33 is 1,542. This is a descent count, not the count of classes Frobenius moves.

## 1. The exact period test

Any obstructed class has a representative fixed by u(x)=x^s+b with relative trace Tr(b)=1, by the translated coset classification. Then u²=T₁ (translation by 1); u fixes infinity and has four-cycles otherwise. For a u-invariant bank S, write L={d:T_d(S)=S}, including the convention that translations fix infinity. It is σ-stable and contains F₂·1. The exact condition for splitting is **1∈Tr(L)**.

Indeed in the semilinear stabilizer take a Sylow 2-subgroup P containing u. It fixes a point of the odd-sized line, necessarily infinity. Its multiplier-and-field-exponent image injects into the order-two field group since K^× is odd, and contains (1,σ). Every lift of order two can be conjugated into P without changing its field exponent. In P any lift is T_d u with d∈L, and its square is T_(1+Tr(d)). An order-two lift gives a descended chart by linear Galois descent (normalize a matrix lift by the surjective scalar norm first); the reverse implication is immediate.

## 2. Exactly s normalized banks per obstructed class

The following also works with a power-of-two relative field degree, replacing squares by the degree-th iterate and using the relative trace. If a projectivity identifies two normalized banks, conjugate the transported cyclic 2-subgroup into a target Sylow 2-subgroup containing u. Multiply the conjugator by a power of u to remove its field exponent. The revised projectivity carries the unique fixed point of its transported T₁ to infinity, so it is affine, and its conjugated semilinear lift has multiplier one. Hence it has form x↦a x+d with a∈F_s^×.

For a given S, put W=Tr(L). The image aS+d is normalized exactly when (1+a^(−1))b+(σ−1)(a^(−1)d) lies in L. Its trace condition is 1+a^(−1)∈W. Since 1∉W, there are |W| admissible multipliers, and each yields s·|L∩ker Tr| choices of d. Thus s·|L| affine maps send S to normalized representatives.

An admissible affine map stabilizing S has aL=L and thus aW=W. If a≠1, then multiplication by a−1 maps W bijectively onto W. But admissibility implies a−1∈W by multiplying 1+a^(−1) by a. This would force 1∈W, contradiction. Therefore the affine stabilizer has precisely |L| elements, all translations. Divide to obtain exactly s representatives. This derivation does not assume generic projective stabilizers. It also proves the optional infinity toggle directly.

## 3. Count the normalized banks by subspace inversion

Let A=Tr⁻¹(F₂)/F₂·1, an e-dimensional F₂-space with hyperplane A₀=ker Tr/F₂·1. For a bank S write J=(L∩Tr⁻¹(F₂))/F₂·1. The indicator of obstruction is 1 precisely when J≤A₀. Möbius invert on subspaces W≤A: write the indicator as sum_(W≤J) alpha(W). Then alpha(0)=1; alpha(W)=0 for nonzero W≤A₀; for a d-space W not contained in A₀,

    alpha(W) = sum_(U≤W∩A₀) mu(U,W)
             = − product_(i=1)^(d−1)(1−2^i) = alpha_d.

The equality follows by the Gaussian binomial theorem with the usual subspace Möbius coefficients. There are 2^(e−d)[e−1 choose d−1]_2 such W, obtained by first selecting their hyperplane intersection and then an outside direction modulo it.

For W=0, any normalized finite bank is a union of u four-cycles, giving F_0. For W outside A₀ let H be its preimage in Tr⁻¹(F₂), of size 2^(d+1). Requiring W≤J means the finite bank is periodic by H. On K/H, u is an involution. A fixed coset solves x^s+x+b∈H; precisely |H|/2 choices of the right-hand target in H have trace one, and each gives s preimages before dividing by |H|. Thus there are s/2 singleton cosets; the remaining cosets pair. Their physical sizes are 2^(d+1) and 2^(d+2), respectively, yielding F_d. Summation gives the numerator, and division by s from Section 2 gives the claimed count.

For the first layer put m=s/2. At X^1 the base m² cancels with −m·m. At X² the first two correcting terms have weights −m and m(m−1)/2 and coefficients m(m−1) and m. Hence the coefficient before division is m³(m−1)/2. When s=2 the formula gives no obstructions in any size.

## Independent replay

All 65,554 masks over F4, F16, and F64 combined were checked by testing every trace-one translation directly, including empty and full banks. The generated counts agreed exactly with the polynomial.

```javascript

function main(e,p){
const s=1<<e,q=s*s,V=Array.from({length:q},(_,x)=>x);
function mul(a,b){let r=0;while(b){if(b&1)r^=a;a<<=1;if(a&q)a^=p;b>>=1;}return r;}
function tau(x){for(let i=0;i<e;i++)x=mul(x,x);return x;}
const tr=x=>tau(x)^x,b=V.find(x=>tr(x)===1),u=x=>tau(x)^b;
const C=[],cid=new Int32Array(q).fill(-1);
for(const x of V)if(cid[x]<0){let y=x;const c=[];do{cid[y]=C.length;c.push(y);y=u(y);}while(x!==y);C.push(c);}
const n=C.length,answer=Array(n+1).fill(0),choice=new Uint8Array(1<<n);
for(let mask=0;mask<choice.length;mask++){
 let split=false;
 for(const d of V)if(tr(d)===1 && V.every(x=>((mask>>>cid[x])&1)===((mask>>>cid[x^d])&1))){split=true;break;}
 if(!split){let h=0,k=mask;while(k){k&=k-1;h++;}answer[h]++;}
}
const bin=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;};
const gauss=(n,k)=>{let a=1n,b=1n;for(let i=0;i<k;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(k-i)-1n;}return a/b;};
for(let k=0;k<=n;k++){
 let t=bin(n,k);
 for(let d=1;d<=e;d++){const g=(1n<<BigInt(e-d))*gauss(e-1,d-1);let a=-1n;for(let i=1;i<d;i++)a*=1n-(1n<<BigInt(i));
 const i=1<<(d-1),j=(q/(1<<(d+1))-s/2)/2;
 if(k%i===0){let y=0n;for(let h=0;h<=s/2;h++)if((k/i-h)%2===0)y+=bin(s/2,h)*bin(j,(k/i-h)/2);t+=a*g*y;}
 }
 if(BigInt(answer[k])!==t||t%BigInt(s))throw Error(JSON.stringify({s,k,finite:answer[k],formula:String(t)}));
}
return {s,b,n,normalized:answer,classes:answer.map(v=>v/s)};
}
console.log([main(1,0x7),main(2,0x13),main(3,0x43)]);
```

## Addendum: exact relative 2-power degree, not just degree two

Let K=F_(s^m), σ(x)=x^s, with s even and m≥2 a power of two. A nonsplit class, and only such a class among the normalized stable classes, is a u-invariant bank passing the same trace-period test 1∉Tr(L). The normal form is u=x^s+b, Tr(b)=1. To see its necessity, a lift with odd norm order can be powered to order m; otherwise its m-th power is a unipotent involution. Conjugate its unique fixed point to infinity. The affine slope has norm one and is normalized away by a scaling (the image of c↦c^(s−1) is the norm-one group). A further scaling in F_s normalizes the nonzero trace of b to 1. The Sylow and affine arguments of Sections 1–2 now give exactly s u-invariant representatives per nonsplit class. The m-th power is T₁ rather than the square; the Galois quotient still has 2-power order, and all the slope and trace computations are unchanged.

There is an exact finite coefficient formula using only a lattice of invariant subspaces and fixed-space dimensions. Put A=Tr⁻¹(F₂)/F₂·1 and A₀=ker Tr/F₂·1. The endomorphism N=σ−1 on A is nilpotent. For each N-invariant W≤A, let H be its preimage in K. Give W=0 weight 1, nonzero W≤A₀ weight 0, and all other W weight alpha_d as above with d=dim_F₂(W/NW). For every divisor j of m put b_j=b+σb+⋯+σ^(j−1)b and

    fixed_H(j) =
        0, if b_j∉H+im(σ^j−1);
        s^j |H ∩ im(σ^j−1)| / |H|, otherwise.

Set c_H(1)=fixed_H(1) and c_H(j)=[fixed_H(j)−fixed_H(j/2)]/j for j>1. The exact projective obstruction polynomial, marking physical bank size, is

    (1+t)/s · sum_(W invariant) alpha(W)
                        product_(j|m)(1+t^(j|H|))^c_H(j).

Indeed the module lattice of an interval U≤W has zero Möbius value unless NW⊆U. For a direct proof induct through the submodules of W/U: only submodules inside the kernel of induced N contribute, and their Gaussian Möbius sum is zero when that kernel is nonzero and proper. If induced N is zero, this is the ordinary Gaussian Möbius function. As NW lies in A₀, the weighted indicator formula reduces to the same hyperplane inversion on W/NW. Finally u^m=T₁ acts trivially on K/H, so its coset permutation has only 2-power cycle lengths dividing m. The displayed fixed formula solves the linear equation σ^j x−x+b_j∈H and divides by |H|. Thus no enumeration of banks is required.

**Example.** For fourth-power Frobenius on F256 (s=4,m=4), the invariant-subspace calculation has just 37 subspaces. It gives 8 obstructed classes each at sizes 8 and 9, 120 each at sizes 16 and 17, and 150,270,089 each at sizes 128 and 129. Directly testing the trace-one shifts on all single and double unions of the 32 finite cycles verifies the first two coefficients. The full-generator square Frobenius on the same field is a different problem and has 6,435 at each middle size.

```javascript

function run(e,m,poly){
const f=e*m,s=1<<e,q=1<<f,V=Array.from({length:q},(_,i)=>i);
const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;a<<=1;if(a&q)a^=poly;b>>=1;}return r;};
const power=(x,j)=>{for(let i=0;i<e*j;i++)x=mul(x,x);return x;};const tr=x=>{let t=0;for(let j=0;j<m;j++)t^=power(x,j);return t;};
const b=V.find(x=>tr(x)===1),up=(x,j)=>{for(let k=0;k<j;k++)x=power(x,1)^b;return x;};
const A=V.filter(x=>(x&1)===0&&(tr(x)===0||tr(x)===1)).map(x=>x>>1);
const add=(L,w)=>{if(L.includes(w))return L;return L.concat(L.map(v=>v^w));};
const bag=[[0]],keys=new Set(["0"]);
for(let i=0;i<bag.length;i++)for(const w of A)if(!bag[i].includes(w)){let L=bag[i];for(let j=0;j<m;j++)L=add(L,power(w<<1,j)>>1);L=L.slice().sort((a,b)=>a-b);const a=L.join();if(!keys.has(a)){keys.add(a);bag.push(L);}}
const n=q/(2*m),res=Array(n+1).fill(0n);
for(const W of bag){
 const out=W.some(x=>tr(x<<1)===1);if(!out&&W.length!==1)continue;
 const NV=new Set(W.map(x=>x^(power(x<<1,1)>>1)));const d=Math.log2(W.length/NV.size);let alpha=out?-1n:1n;if(out)for(let j=1;j<d;j++)alpha*=1n-(1n<<BigInt(j));
 const H=new Set(W.flatMap(x=>[x<<1,(x<<1)^1])),P=Array(n+1).fill(0n);P[0]=1n;let last=0;
 for(let j=1;j<=m;j*=2){let fx=0;for(const x of V)if(H.has(x^up(x,j)))fx++;fx/=H.size;const c=(fx-last)/j;last=fx;const w=j*H.size/(2*m);if(c && !Number.isInteger(w))throw Error("not on the cycle lattice");for(let t=0;t<c;t++)for(let k=n;k>=w;k--)P[k]+=P[k-w];}
 P.forEach((v,i)=>res[i]+=v*alpha);
}
let qc=res.map(x=>{if(x%BigInt(s))throw Error("not integer");return Number(x/BigInt(s));});
const cyc=[],seen=new Set();for(const x of V)if(!seen.has(x)){let y=x,c=[];do{seen.add(y);c.push(y);y=up(y,1);}while(y!==x);cyc.push(c);}
const A1=V.filter(x=>tr(x)===1),N=cyc.length,small=[];
for(const k of [1,2]){let v=0;for(let i=0;i<N;i++)for(let j=k===1?i:i+1;j<(k===1?i+1:N);j++){const Z=new Set([...cyc[i],...cyc[j]]);if(!A1.some(d=>[...Z].every(x=>Z.has(x^d))))v++;}if(v/s!==(qc[k]??0))throw Error("bad");small.push(v/s);}
return {s,m,invariantSubspaces:bag.length,normalizedStart:small,counts:qc};
}
console.log([run(2,4,0x11b),run(3,2,0x43),run(1,8,0x11b)]);
```
