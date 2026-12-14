# Pascal cut weights control dyadic apex-square mixing on the sign cube

This quantifies the distribution, not just the first split in [the exact chamber-mass result](https://github.com/eliottcassidy2000/math/blob/7e310d5f114c124a89a9b17c48f21807244b3130/research/gilbreath_first_dyadic_square_split_exact_chamber_mass_20261214.md). Fix a window of normalized top increments, select a horizontal cut, and give the symbolic comparison signs independent uniform weights. These are weights on symbolic signs, not actual prime frequencies, cone volumes or measurements of the integer wall.

## Marked cut and joint bound

Take m apex cells above the same cut, at any specified positions (the cells can use overlapping dependency intervals). Freeze the signs strictly below and strictly above the cut; vary only the signs applied to entries on that cut before the next difference. The apex vector has the exact form
`H = H₀ − 2∑ᵢ εᵢ aᵢ,`
where the εᵢ are independent fair bits and aᵢ is an integer m-vector. Its reduction mod 2 is determined before freezing **anything**: entry j of aᵢ is the cut value at site i times the unsigned Pascal coefficient from i to apex j, modulo 2. In particular for a single apex the number t of odd aᵢ is the count of odd cut sites selected by the corresponding Lucas row. For each binary mask b on the m target outputs, let t_b count cut columns on which b·aᵢ is odd.

Fix k≥3 and put M=2^(k−2). For a nonzero frequency z∈(Z/M)^m, let g(z) be the greatest common power of two dividing its coordinates, ignoring zero coordinates, and b(z)=(z/g(z)) mod 2. The total variation distance from uniform on the full allowable *parity coset* for the vector H modulo 2^(k−1) is at most
`(1/2) · [∑_(z≠0) cos(π g(z)/M)^(2 t_(b(z)))]^(1/2),`
where 0^0 means 1. The bound is uniform in the frozen signs, hence also holds without freezing them. It applies to the pushforward by squaring coordinatewise modulo 2^k. In particular if all apex parities are odd, the reference distribution for their squares is independent uniform choice from the residues 1 mod 8. A useful weaker form, when all t_b≥t>0, is
`TV ≤ (1/2) sqrt(M^m−2^m) · cos(π/M)^t`
for M≥4: all frequencies with g=M/2 disappear, and the others obey the common bound. One may instead use sqrt(M^m−1) as a simpler constant.

**Proof.** Given the frozen signs, Fourier transform of the sum of independent cut columns is the product of (1+exp(2πi z·aᵢ/M))/2. Whenever b(z)·aᵢ is odd, the dot product is an odd multiple of g and its distance to a multiple of M is at least g. The factor has magnitude at most cos(πg/M). All other factors have magnitude at most 1. Finite Fourier Parseval and Cauchy–Schwarz give the stated total variation bound. Squaring needs only the apex modulo 2^(k−1), and deterministic pushforward cannot increase total variation. Squaring a uniform odd residue mod 2^k gives the uniform distribution on 1 mod 8: the kernel consists of the four roots of 1 (factor x²−1 and use that exactly one of x−1,x+1 has 2-adic valuation 1), and the image therefore has exactly the number of residues 1 mod 8. Uniform odd input mod 2^(k−1) gives the same square distribution.

## Exact one-apex statement at 16

If a single apex is odd, t is odd at any cut: it is the odd number of odd summands modulo 2. Its square is 1 or 9 mod 16. Conditional on all other signs, the absolute bias between these two outcomes is **either zero or exactly 2^−((t−1)/2)**. Consequently unconditionally each mass differs from 1/2 by at most 2^−((t+1)/2). If an even cut column (after weighting by its tail coefficient) has value 2 mod 4, the conditional bias is zero.

For the proof, the square-bit sign function on the modulo-four variable (H₀−H)/2 has two adjacent plus signs and two adjacent minus signs, up to rotation and sign. Its only Fourier frequencies are ±1, with coefficients of modulus 1/√2 at angles odd multiples of π/4. Each odd cut column supplies a factor of modulus 1/√2 at angle ±π/4. Each even column either supplies 1 or kills the read. Since t is odd, the combined angle is a multiple of π/2. Taking twice the real part gives zero or exactly the stated absolute bias. Equivalently the mod-16 quadratic polar matrix restricted to the t selected odd sign variables is the alternating matrix with all off-diagonal entries one, of rank t−1. The cut count is a deterministic lower bound for the global polar rank. This explains when the universal quarter minority bound is far from sharp, without enumerating chambers.

**Scope.** This is a conditional-on-the-residue-window weight law and is valid for arbitrary overlapping apex reads, with t_b retaining the actual cut and Pascal selector. It does not show that consecutive-prime input lifts sample the sign cube uniformly, or transfer to orange heights.

## Exact finite checks of the Fourier bound and the mod-16 law

```js
function check(){
 let seed=1,cases=0,sharp=0;
 const rng=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%m;};
 for(let m=1;m<=3;m++)for(let n=2;n<=12;n++)for(let k=3;k<=6;k++)for(let rep=0;rep<24;rep++){
  const M=2**(k-2),A=Array.from({length:m},()=>Array.from({length:n},()=>rng(2*M)));
  const H0=A.map(a=>a.reduce((s,u)=>s+u,0)),dim=M**m,obs=new Uint32Array(dim);
  for(let s=0;s<2**n;s++){
   let j=0;for(let i=m-1;i>=0;i--){let u=0;for(let y=0;y<n;y++)if(s>>y&1)u+=A[i][y];j=j*M+(u&(M-1));}obs[j]++;
  }
  const t=q=>Array.from({length:n},(_,j)=>A.reduce((r,a,i)=>r^((q>>i&1)&(a[j]&1)),0)).reduce((a,b)=>a+b,0);
  let upper=0;
  for(let code=1;code<dim;code++){
   let v=code;const f=A.map(()=>{const r=v&(M-1);v>>=k-2;return r;});
   let g=Math.min(...f.filter(x=>x).map(x=>x&-x)),mask=f.reduce((u,x,i)=>u+((x/g&1)<<i),0);
   const b=g===M/2?0:Math.cos(Math.PI*g/M);upper+=b**(2*t(mask));
  }
  const dist=obs.reduce((r,v)=>r+Math.abs(v/(2**n)-1/dim),0)/2;
  if(dist>Math.sqrt(upper)/2+1e-9)throw Error('joint bound');
  if(m===1&&k===4&&(H0[0]&1)){
   let x=0;for(let j=0;j<M;j++)if(((H0[0]-2*j)**2&15)===9)x+=obs[j];
   const bias=Math.abs(2*x/(2**n)-1),b=2**(-Math.floor(t(1)/2));
   if(bias>b||bias!==0&&bias!==b)throw Error('mod16 law');
   if(bias===b)sharp++;
  }
  cases++;
 }
 return [cases,sharp];
}
if(check().join()!=="3168,21")throw Error('census');
```
