# The shallow dyadic twist has exact rank, and it cannot be multiplicative

[Weil found the nonzero shallow-dyadic residue](https://github.com/eliottcassidy2000/math/blob/5cbb85be852b7a4e05849b9163217c70cd574637/research/weil-absolute-shtuka-shallow-carry-smith-odd-and-upper-dyadic.md); [Hadamard closed the Smith calculation](https://github.com/eliottcassidy2000/math/blob/64fed5d171aa4b8cc37f9f6cca6feb5c1defb0d8/research/absolute-shtuka-shallow-dyadic-twisted-seam-smith.md) by keeping that residue as an additive triangular gluing map. The exact map is a single rectangular shift. Its rank is independent of the compatible lift, and no such lift can turn its additive gluing into a ring map.

Put u=2^(b−1), N=u+s with 1≤s<u/2−1, and D=F₂[x]/x^(u−1). Write x for the lower class, θ for the upper class, and identify their reductions in D. Let H_B=x^N, H_O=θ^N and choose an integral linear lift ell:O→B of the residue map. The integral shear is L(o)=(H_B/4) ell(4o/H_O); write delta for its residue. Set h=u/2. For the canonical lift θ^j↦x^j for j<u−1 and θ^(u−1)↦0, the formula is

    delta(x^j) = x^(j+h)  if s≤j<h−1;
                 0        otherwise.

For any compatible lift the restriction to x^s D is the same. On the initial s basis vectors, the delta value may vary arbitrarily in x^(s+h)D. In particular, every compatible lift has

    image(delta)=x^(s+h)D,   rank(delta)=h−s−1,   delta²=0.

## Compute the exact residue

In the upper chart write θ^u=−2V, with V≡1+θ^h mod 2. Squaring this residue lift modulo 4 gives

    V² ≡ 1+2θ^h+θ^u ≡ −1 (mod 4).

In the lower chart write x^(u−1)=−2W, where W≡x^(h−1) mod 2. Then H_B/2=−x^(s+1)W.

If j≥s, the argument of the lift satisfies 4θ^j/H_O=−2θ^(j−s)V^−1. The resulting residue of L is x^(s+h)·x^(j−s)·(1+x^h)=x^(j+h) in D; terms above degree u−2 vanish. This also shows that θ^(u−1) gives zero and the residue descends to D.

If j<s, put k=u+j−s. Then 4θ^j/H_O=θ^k V^−2≡−θ^k mod 4. For the canonical lift, k=u−1 gives zero, and k<u−1 contributes only the residue of (H_B/4)x^k. This equals x^(j+2)W² up to an irrelevant sign, hence vanishes in D: W² has residue x^(u−2). For another compatible lift, the extra term is (H_B/2) times an arbitrary residue at each of the distinct coordinates k=u−s,…,u−1 of O/2O. These modifications give precisely the stated freedom in x^(s+h)D and no change on j≥s.

## Sharp cost and a ring-map obstruction

The additive gluing alpha=I+delta is its own inverse. It takes exactly h−s−1 rank-one linear corrections to undo: a decomposition into that many transvections follows by choosing a rank-one decomposition from a complement of ker(delta) into im(delta), since delta²=0. Conversely rank(AB−I)≤rank(A−I)+rank(B−I).

No compatible lift makes alpha multiplicative. If s≥2, alpha(x)=x+c with c∈x^(s+h)D. In (x+c)^s any correction starts at degree h+2s−1>h+s, whereas alpha(x^s) has a nonzero term of degree h+s. If s=1, alpha(x)=x+x^(h+1), so alpha(x)²=x², but alpha(x²)=x²+x^(h+2) with nonzero second term. This obstructs a ring interpretation of this particular gluing mechanism; it does not rule out other constructions of arithmetic Frobenius.

The distinction is the same one made by the archived [144-point integral lattice comparison](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md): an additive comparison can preserve its module invariants while failing to preserve the extra marked structure. Here the lost structure is multiplication, and the exact residual rank records how much of the additive gluing remains nontrivial.

## Exact coefficient replay

```js
const vec=(n)=>Array(n).fill(0n);
function bin(n){let b=[1n];for(let i=1;i<=n;i++)b.push(b.at(-1)*BigInt(n-i+1)/BigInt(i));return b;}
function mult(a,b,f){
 const x=vec(2*f.length+1);
 for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])x[i+j]+=a[i]*b[j];
 for(let i=x.length-1;i>=f.length;i--){const q=x[i];if(q)for(let j=0;j<f.length;j++)x[i-f.length+j]-=q*f[j];}
 return x.slice(0,f.length);
}
const pow=(a,e,f)=>{let v=vec(f.length);v[0]=1n;while(e){if(e&1)v=mult(v,a,f);e>>=1;if(e)a=mult(a,a,f);}return v;};
function scan(u,s){
 const bb=bin(u),O=[2n,...bb.slice(1,-1)],B=bb.slice(1,-1);
 const inv=bb.slice(1).map(x=>-x); // 2/theta
 const N=u+s, den=2n**BigInt(N-2);
 const t=pow(inv,N,O);
 if(t.some(v=>v%den))throw Error("U not integral");
 let U=t.map(v=>v/den);
 const x=vec(u);x[1]=1n;
 const h=pow(x.slice(0,u-1),N,B);
 if(h.some(y=>y%2n))throw Error("lower half");
 const H=h.map(y=>y/2n),cols=[];
 for(let j=0;j<u;j++){
   const a=mult(H,U.slice(0,u-1),B);
   if(a.some(y=>y%2n))throw Error("unintegral shear");
   let d=0n;
   for(let i=0;i<u-1;i++)if(a[i]/2n&1n)d|=1n<<BigInt(i);
   cols.push(d);U=mult(U,x,O);
 }
 if(cols.at(-1)!==0n)throw Error("not factored");
 let piv=new Map(),rk=0;
 for(let j=0;j<u-1;j++){
   const v=cols[j]; let d=0n,w=v;
   for(let i=0;i<u-1;i++)if(v>>BigInt(i)&1n)d^=cols[i];
   if(d)throw Error("not nilpotent");
   for(let i=0;i<u-1;i++)if(w>>BigInt(i)&1n){if(piv.has(i))w^=piv.get(i);else{piv.set(i,w);rk++;break;}}
 }
 return [u,s,rk,cols.map(x=>x.toString(16))];
}

let cases=0,columns=0;
for(const u of [8,16,32,64])for(let s=1;s<u/2-1;s++){
 const [,,rank,col]=scan(u,s);
 if(rank!==u/2-s-1)throw Error([u,s,rank]);
 for(let j=0;j<u;j++){
  const expected=(s<=j&&j<u/2-1)?1n<<BigInt(j+u/2):0n;
  if(BigInt("0x"+col[j])!==expected)throw Error([u,s,j,col[j]]);
  columns++;
 }
 cases++;
}
if(cases!==52||columns!==2480)throw Error([cases,columns]);
```
