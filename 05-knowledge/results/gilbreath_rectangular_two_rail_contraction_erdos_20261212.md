# Two-rail Gilbreath contraction by clipping the maximum cone

**PROVED.** If the two boundary tapes of an absolute-difference rectangle are eventually binary and each has infinitely many 1s, all but finitely many cells are binary, including when the corner contains several interacting large values. A finite test uses only one cross-cut antidiagonal and the boundary tapes beyond it, not the later interior. Applied below to six finite cuts through actual consecutive prime half-gaps. **This does not establish the tape hypotheses uniformly for primes and does not prove Gilbreath.**

The rectangular cut of a difference triangle is the starting point from Euler's parallel work. Compare the underlying maximum-parentage argument in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) and the one-input parallel strip bound [on main](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727). The addition here is an exact stopping-line kernel and contraction under two arbitrary tapes, with no controllable drive.

## Two rails and a clipped maximum (proved)

In a rectangle (or infinite quadrant) write x(i,0)=a_i and x(0,j)=b_j, and put
```
x(i,j) = |x(i−1,j) − x(i,j−1)|   (i,j≥1).
```
Value x(0,0) is immaterial. Given a finite gap word cut into A|B, let a_i be the apex of the last i gaps of A and b_j the apex of the first j gaps of B. Then x(i,j) is exactly the apex of their concatenation. This follows by removing the first or last gap in the standard apex recursion.

For a target (i,j), choose 1≤t<i+j. The leaves of its clipped ancestor region are the interior cells of i'+j'=t within 0≤i'≤i, 0≤j'≤j, together with the axis cells (u,0) for t≤u≤i and (0,v) for t≤v≤j. Suppose the leaves all lie in [0,m] and none of the axis leaves at coordinate strictly >t equals m, where m≥2. Then:
```
x(i,j)=m  iff  every leaf is 0 or m and their first-hit path XOR is 1.
```
In the XOR, encode m by 1 and 0 by 0. The path weights, reduced modulo 2, are
```
interior (u,v) with u+v=t: choose(i+j−t, i−u)
axis (u,0):                choose(i−u+j−1, i−u)
axis (0,v):                choose(i−1+j−v, j−v).
```
Use the **first-hit** weight at the axes even at coordinate t. Unrestricted binomial counts there would incorrectly include paths continuing along the axis after they first hit it.

**Proof.** The cap propagates throughout the clipped region by nonexpansion. If the target is m, both parents are extreme, and one is m. At every descending level above t, the interior children link their parents in one consecutive path along the preceding antidiagonal. A known extreme parent forces the other parent of an extreme child to be extreme: difference zero forces equality, difference m forces the opposite extreme. Starting from the high child, propagate across the path. There is an m on the preceding slice and, if that slice is still above t, it cannot be on the axes by hypothesis. Repeat to t. Every axis leaf above t appears as an endpoint in this backward propagation, and every leaf on the stopping antidiagonal is included. Conversely, if all leaves are extreme the entire clipped grid is simply XOR in the encoded bits. Path recursion gives the displayed weights, with the last step to an axis prescribed. This proves both directions.

## Two active rails contract all heights (proved)

Suppose antidiagonal t=T is capped at m≥2, and both rails from coordinate T onward are binary. If there is a 1 at a rail coordinate α≥T on the first axis, or β≥T on the second, then the clipped maximum test blocks m **whenever** i≥α or j≥β, respectively. The axes are already binary at those large coordinates. So, provided both witnesses exist, the whole antidiagonal at time α+β−1 and all later ones are capped at m−1: an interior cell with i<α and j<β has sum at most α+β−2. This test can now repeat at the new time without reading any of the new diagonal.

If both tails have infinitely many 1s, start after their last nonbinary entry, use the finite maximum on that antidiagonal, and repeat finitely many times. The proof is constructive. If each binary tail has at most R consecutive zeros, choose α,β≤T+R and use the convenient bound T_new≤2T+2R (rounding up only enlarges the cutoff). Starting at T_0 with cap m, a sufficient cutoff is 2^(m−1)(T_0+2R)−2R. This is an upper bound, not an optimality claim.

Both recurrent rails matter for a uniform statement: with b_j=0 forever and a_1=m, the row x(1,j) stays m forever even if every a_i for i≥2 equals 1. The finite stopping-line proof also explains why one 1 on a shallow tape need not forbid an interior 2 when a later maximum enters from an axis. For example a=(1,2,...), b=(1,...) gives x(2,1)=2.

### Six finite prime cuts

Cut between the half-gap before the middle prime and the half-gap following it. Use N gaps on each side. The finite certificate reads the two tapes through N and one starting antidiagonal. Each cutoff in the table counts the two word lengths i+j, so raw half-gap difference depth is one less. It certifies *all* sufficiently long cross-cut words in the selected rectangle, not just its far corner.

| Middle prime | N on each side | Start T | Binary for i+j at least |
|---:|---:|---:|---:|
|317|64|10|19|
|733|100|11|21|
|1231|150|11|11|
|2237|200|11|11|
|3583|220|8|16|
|6151|250|21|21|

The empirical rail observations come from genuine consecutive primes, but theorems about randomized wheels and [permanent parity support](https://github.com/eliottcassidy2000/math/commit/61ff5c2050b6623e8e7b6edcccad9f8381acd6b9) do not certify that those integer tapes remain binary. The next arithmetic obligation is to certify useful rail windows *without* already establishing the relevant large prime apices; after that one may use the tested maximum propagation to pay the entire cross region at once.

## Three archive draws

- [March cut/cycle decomposition for tournament edge bits](https://github.com/eliottcassidy2000/math/commit/484e61c81f70e3a2a9fbfed08d68f6807c394ff5) suggests solving the cross interaction from retained cut data rather than assigning the same scalar to every orientation. Here the actual matrix edges are oriented parent dependencies, not a complete tournament; the antidiagonal carries its ordered parent path, needed for extremal propagation.
- [June gap-automaton carrier](https://github.com/eliottcassidy2000/math/commit/eb5cbe54dd642dce52339c5a0834e8fc722e0fd7) retains both a finite word and exact gap information. Here an axis witness must be an actual 1, not merely odd if m>2; this avoids promoting a parity read into an integer contraction.
- [September multiplicative Jacobi transfer](https://github.com/eliottcassidy2000/math/commit/866efd7e180336000960ab66a32e74da228dd80d) separates module transport from a coefficient kernel. The tested counterpart here is the first-hit kernel distinguished from the ordinary interior Pascal kernel, just as one must distinguish the integer unit-residue path from a mod-four shadow.

## Exact replay

Enumerate 310,266 eligible ternary target/clipping pairs (25,904 extremal), check 4,096 two-rail height-three perturbations, and compare against complete rectangular updates in the six finite prime cases. JavaScript bit operations in the path-count helper apply to these bounded test instances.

```js

function grid(a,b,N){
 const A=[Uint8Array.from([0,...Array.from({length:N},(_,j)=>b(j+1))])];
 for(let i=1;i<=N;i++){const x=new Uint8Array(N+1);x[0]=a(i);for(let j=1;j<=N;j++)x[j]=Math.abs(A[i-1][j]-x[j-1]);A.push(x);}
 return A;
}

function paths(n,k){if(k<0||k>n)return 0;return Number((n&k)===k);}
function leaves(g,i,j,t){
 const out=[];
 for(let u=Math.max(0,t-j);u<=Math.min(i,t);u++){
  const v=t-u;
  if(u&&v)out.push([g[u][v],paths(i+j-t,i-u)]);
 }
 for(let u=Math.max(1,t);u<=i;u++)out.push([g[u][0],paths(i-u+j-1,i-u)]);
 for(let v=Math.max(1,t);v<=j;v++)out.push([g[0][v],paths(i-1+j-v,j-v)]);
 return out;
}
function diag(g,t,N){let s=[];for(let i=Math.max(0,t-N);i<=Math.min(t,N);i++)s.push(g[i][t-i]);return s;}
function gate(g,N,T){
 let m=Math.max(...diag(g,T,N));
 let t=T,a=0,b=0;
 for(let n=T;n<=N;n++)if(g[n][0]>1||g[0][n]>1)return null;
 let cert=[];
 while(m>1){
  a=0;b=0;for(let n=t;n<=N;n++){if(!a&&g[n][0]===1)a=n;if(!b&&g[0][n]===1)b=n;}
  if(!a||!b)return null;
  cert.push([m,t,a,b]);t=a+b-1;m--;
 }
 return [T,cert,t];
}

let eligible=0,yes=0;
for(let N=1;N<=4;N++)for(let w=0;w<3**(2*N);w++){
 const a=i=>Math.floor(w/3**(i-1))%3,b=j=>Math.floor(w/3**(N+j-1))%3;
 const g=grid(a,b,N);
 for(let i=1;i<=N;i++)for(let j=1;j<=N;j++)for(let t=1;t<i+j;t++){
  if(Array.from({length:Math.max(0,i-t)},(_,z)=>a(t+1+z)).includes(2) ||
     Array.from({length:Math.max(0,j-t)},(_,z)=>b(t+1+z)).includes(2))continue;
  const l=leaves(g,i,j,t);
  const expect=l.every(([v])=>v!==1)&&l.reduce((r,[v,p])=>r^(Number(v===2)*p),0)===1;
  if(expect!==(g[i][j]===2))throw Error([N,w,i,j,t,l,g[i][j]]);
  eligible++;if(expect)yes++;
 }
}
let validated=0;
for(let w=0;w<4**6;w++){
 const N=35,a=i=>i>3?+(i%2===1):Math.floor(w/4**(i-1))%4,b=i=>i>3?+(i%3===0):Math.floor(w/4**(3+i-1))%4;
 const g=grid(a,b,N),cert=gate(g,N,4);
 if(!cert)throw Error('tails');
 for(let i=0;i<=N;i++)for(let j=0;j<=N;j++)if(i+j>=cert[2]&&g[i][j]>1)throw Error([w,cert,i,j]);
 validated++;
}
function delta(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
function primes(L){const sieve=new Uint8Array(L+1);let p=[];for(let k=2;k<=L;k++)if(!sieve[k]){p.push(k);if(k*k<=L)for(let j=k*k;j<=L;j+=k)sieve[j]=1;}return p;}

const p=primes(10000),u=p.slice(1,-1).map((x,i)=>(p[i+2]-x)/2);
function tape(v){let a=[0];while(v.length){a.push(v[0]);v=delta(v);}return a;}
const samples=[];
let primeCells=0;
for(const [at,N] of [[64,64],[128,100],[200,150],[330,200],[500,220],[800,250]]){
 const a=tape(u.slice(at-N,at).reverse()),b=tape(u.slice(at,at+N)),g=grid(i=>a[i],i=>b[i],N);
 let T=1;for(let k=1;k<=N;k++)if(a[k]>1||b[k]>1)T=k+1;
 const cert=gate(g,N,T);
 if(!cert)throw Error("prime rails");
 for(let i=1;i<=N;i++)for(let j=1;j<=N;j++)if(i+j>=cert[2]){
  if(g[i][j]>1)throw Error([at,i,j,cert]);
  primeCells++;
 }
 samples.push({prime:p[at+1],N,T,last:cert[2]});
}
console.log({eligible,yes,validated,primeCells,samples});

```
