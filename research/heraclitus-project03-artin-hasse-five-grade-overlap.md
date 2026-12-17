# Project 03: the five-grade Artin–Hasse overlap, including the asymmetric channels

**Proved for p>=5 and N<=5(p−1).** Extend the [Artin–Hasse residue-block calculation](https://github.com/eliottcassidy2000/math/blob/c63411482b421c86199b281ace4c3fd8e7c6056c/research/project03-artin-hasse-residue-block-relative-smith.md) and the concurrent [four-grade and generic Smith result](https://github.com/eliottcassidy2000/math/blob/e93abc44713bdccd01baa190057c9ca3ff302b6d/research/ramanujan-project03-artin-hasse-four-grade-and-generic-smith.md). New here are the exceptional five-grade blocks. They give the complete relative list up to degree 5(p−1), not just the largest loss.

## Relative exponents

Compare the tame monomial lattice A and wild logarithmic lattice B in the same truncated Z_p jet. Use the previously verified integral Artin–Hasse coordinate, and set h=p−1. The constant is unchanged. A positive residue block starts at j in 1,...,h and has n=1+floor((N−j)/h) grades (if N>=j). For the five-grade blocks the relative exponents of B in A are

    representative j      relative Smith exponents
            1              −2,−1,−1,+1,+3
            2              −2,−2, 0,+1,+3
            3              −3,−2, 0,+2,+3
            ≥4             −4,−2, 0,+2,+4

Use the earlier one-, two-, three- and four-grade profiles for the remaining blocks. The first four-digit channel occurs precisely at N=4p: j=4 must be present with five grades, and the earlier five-grade blocks j=1,2,3 have maximum absolute exponent three. At N=5(p−1), writing profiles by multiplicities of cyclic orders p,p²,p³,p⁴, the wild-side overlap quotient B/(A∩B) has multiplicities (2,p,1,p−4) and the tame-side quotient A/(A∩B) has (2,p−3,3,p−4). Both indices are p^(6p−11), but the groups differ. The earlier onset of asymmetry, degree 3p−2, is the separate four-grade phenomenon established in the concurrent result.

## A finite polynomial certificate, uniform over all these primes

In the degree range used, the Artin–Hasse logarithm has only z and z^p/p: the next term z^(p²)/p² cannot enter because N<p². On the block with representative j, rows r and columns c start at zero and have entries

    p^(c−r) binom(j+c(p−1), r−c).

A binomial with negative lower argument is zero. For a k-row minor, pull out the common p-power p^(sum(c)−sum(r)). The remaining determinant is polynomial in p with denominators prime to p, since n<=5. For generic j>=n−1, the maximum displacement k(n−k) is attained at the bottom k rows and first k columns. Modulo p its entries are binom(j−c,r−c). This equals binom(j,r) binom(r,c)/binom(j,c), and both factored binomials are units. After removing row and column factors, the remaining binomial matrix evaluates degrees 0,...,k−1 on consecutive distinct row labels. Its determinant is a unit. Thus the minimum valuation of k-minors is −k(n−k).

For exceptional j<n−1 write X in place of p and multiply each unweighted entry by (n−1)!, leaving integer polynomials. For every k compute the minimum, over nonzero such determinants, of its X-order plus sum(c)−sum(r); call it b_k. Compute also the gcd G_k of leading coefficients from the minors attaining b_k. The exact certificate below enumerates these at most 100 minors at a size, computes integer polynomial determinants by Laplace expansion, and gives the following pairs b_k:G_k in increasing k:

    n=4 j=1:  −1:3    −2:18   −2:108
    n=4 j=2:  −2:6    −3:18   −2:216
    n=5 j=1:  −2:8    −3:96   −4:2304  −3:110592
    n=5 j=2:  −2:4    −4:96   −4:2304  −3:110592
    n=5 j=3:  −3:24   −5:192  −5:4608  −3:331776

Every G_k is a product of powers of 2 and 3. Thus for p>=5 at least one extremal leading coefficient is a unit; higher terms of that determinant cannot cancel it. All others are bounded by their polynomial orders. Each b_k is therefore the actual minimum valuation, uniformly over p>=5, not an extrapolation from finitely many primes. The full determinant is one, so append b_n=0 and take differences. The n=4 lines separately agree with the concurrent proof. The polynomial certificate as stated does not cover p=3; the independent replay includes its known four-grade range only.

This is a computation of the marked local overlap groups. The [original Project 03 stride and offset declarations](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) do not provide a global gluing map for these local lattices. Also distinct from the [sharp affine threshold for the unnormalized split branch](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7cc544be979ba5cf2607429611aff3f27ceaaee0/sources/project03-wild-jet-sharp-affine-stride-threshold.md): that computes absolute Smith factors before normalization, not this relative overlap.

## Exact polynomial certificate

```js

const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
const add=(a,b,sign=1n)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+sign*(b[i]??0n)));
function mul(a,b){if(!a.length||!b.length)return [];let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return trim(c);}
const fact=k=>{let a=1n;for(let j=2;j<=k;j++)a*=BigInt(j);return a;};
function binomScaled(j,c,d,n){if(d<0)return [];let P=[fact(n-1)/fact(d)];for(let k=0;k<d;k++)P=mul(P,[BigInt(j-c-k),BigInt(c)]);return P;}
function det(A){if(!A.length)return [1n];let P=[];for(let c=0;c<A.length;c++)P=add(P,mul(A[0][c],det(A.slice(1).map(a=>a.filter((_,i)=>i!==c)))),c%2?-1n:1n);return P;}
function sub(n,k,start=0){if(!k)return [[]];let S=[];for(let i=start;i+k<=n;i++)for(const a of sub(n,k-1,i+1))S.push([i,...a]);return S;}
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function certify(n,j){
 let costs=[];for(let k=1;k<n;k++){let b=Infinity,G=0n;
 for(const R of sub(n,k))for(const C of sub(n,k)){
  const Q=det(R.map(r=>C.map(c=>binomScaled(j,c,r-c,n))));let t=Q.findIndex(x=>x!==0n);if(t<0)continue;
  let v=t-R.reduce((a,b)=>a+b,0)+C.reduce((a,b)=>a+b,0);
  if(v<b){b=v;G=0n;}if(v===b)G=gcd(G,Q[t]);
 }costs.push([b,G.toString()]);}return costs;
}
for(let n=4;n<=5;n++)for(let j=1;j<n-1;j++)console.log(n,j,certify(n,j));
```

## Independent original-coordinate replay

Adapted from the first Artin–Hasse note; this computes relative minors by pivoting actual logarithm powers in T, not by the residue blocks or the exceptional certificate. It checked 108 pairs (p,N).

```js
function verify(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=(a,m)=>{let b=m,s=1n,t=0n;while(b){let q=a/b;[a,b]=[b,a%b];[s,t]=[t,s-q*t]}if(a!==1n)throw Error('nonunit');return (s%m+m)%m};
let cases=0;
for(const q of [3,5,7,11])for(let N=1;N<=(q===3?4:5)*(q-1);N++){
 const p=BigInt(q); let D=1n;for(let k=1n;k<=N;k++)D=D*k/gcd(D,k);
 const shift=D%p===0n?N:0, M=p**BigInt(shift+5), pow=Array.from({length:N+1},(_,i)=>D**BigInt(i)%M);
 const C=Array.from({length:N+1},()=>Array(N+1).fill(0n));
 let u=Array(N+1).fill(0n);u[0]=1n;for(let j=0;j<=N;j++){
 for(let i=0;i<=N;i++)C[i][j]=u[i]*pow[N-j]%M;
 let v=Array(N+1).fill(0n);for(let i=0;i<=N;i++)for(let k=1;k<=N-i;k++)v[i+k]=(v[i+k]+u[i]*(D/BigInt(k))*BigInt(k%2?1:-1))%M;
 u=v.map(x=>(x+M)%M);}
 const val=x=>{if(!x)return shift+5;let k=0;while(x%p===0n){k++;x/=p}return k;};
 let e=[];for(let j=0;j<=N;j++){
 let a=j,b=j;for(let i=j;i<=N;i++)for(let k=j;k<=N;k++)if(val(C[i][k])<val(C[a][b]))[a,b]=[i,k];
 [C[a],C[j]]=[C[j],C[a]];for(let i=j;i<=N;i++)[C[i][b],C[i][j]]=[C[i][j],C[i][b]];
 let v=val(C[j][j]), d=p**BigInt(v), m=M/d, z=inv(C[j][j]/d,m);e.push(v-shift);
 for(let i=j+1;i<=N;i++){let t=C[i][j]/d*z%m; for(let k=j+1;k<=N;k++)C[i][k]=((C[i][k]-t*C[j][k])%M+M)%M;}
 }
 let wanted=[0];for(let j=1;j<q&&j<=N;j++){let l=1+Math.floor((N-j)/(q-1));if(l===1)wanted.push(0);else if(l===2)wanted.push(-1,1);else if(l===3)wanted.push(...(j===1?[-1,0,1]:[-2,0,2]));else if(l===4)wanted.push(...(j===1?[-1,-1,0,2]:j===2?[-2,-1,1,2]:[-3,-1,1,3]));else wanted.push(...(j===1?[-2,-1,-1,1,3]:j===2?[-2,-2,0,1,3]:j===3?[-3,-2,0,2,3]:[-4,-2,0,2,4]));}
 wanted.sort((a,b)=>a-b);if(String(e)!==String(wanted))throw Error([q,N,e,wanted].join(':'));cases++;
}
return cases;}
console.log(verify());
```
