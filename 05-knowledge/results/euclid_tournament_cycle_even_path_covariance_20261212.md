# Tournament cycle counts: the even-path dictionary

The March [cycle-hierarchy worksheet](https://github.com/eliottcassidy2000/math/blob/49304bec52fa6e5fe46122050cbeaab0d573c25d/04-computation/creative_connections.py) and the Slack correction to its five-cycle mean suggest asking which cycle fluctuations actually carry different information. For independent fair edges, there is an exact answer at every size.

## Fourier formula

Let S_uv = +1 if u points to v and -1 otherwise, so S_vu = -S_uv. The upper-triangular entries are independent centered Rademacher variables. Write C_m for the number of simple directed m-cycles counted up to rotation, with m >= 3. For an undirected simple path P of even length define X_P as the product of the entries along it; reversing it gives the same sign. Likewise X_Q for an even undirected cycle and X_F for the product of its path components if F is a disjoint union of even paths.

The constant term of C_m is (n)_m/(m*2^m). If F has c >= 1 nontrivial path components, k edges, and v = k+c vertices, then its coefficient multiplying X_F is

    a_m(k,c) = 2^(c-m) (m-k-1)! binom(n-k-c,m-k-c),  v <= m.

It is zero if v > m. The only other terms are undirected m-cycles Q when m is even; each multiplies X_Q with coefficient 2^(1-m). All unlisted masks vanish.

Proof: expand the product of (1+S_uv)/2 around each directed cyclic order. A proper subset of its edges is a union of paths. Contract the selected path components into blocks. After choosing the unused vertices, there are (m-k-1)! cyclic orders of blocks and 2^c directions of the nontrivial blocks. Reversing a block multiplies the selected product by (-1)^(path length), so odd components cancel independently. If the selected mask is the whole cycle, its two orientations instead cancel precisely when m is odd. Each retained term is a distinct Walsh character up to its chosen reference sign. No trace approximation or large-n limit is involved.

For covariance, sum N_n(lambda) a_a(k,c) a_b(k,c) over multisets lambda of positive even path lengths, with c parts and sum k, where

    N_n(lambda) = (n)_(k+c) / (2^c * product_j multiplicity_j!).

When a=b is even, add (n)_a * 2^(2-2a)/(2a) for full cycles. This uses orthogonality across different edge masks, not independence of the resulting motif statistics.

## First two residuals

Write W for the wedge sum and P for the length-four path sum. The wedge is exactly (n(n-1) - ||S 1||^2)/2, obtained by expanding the squares of row sums. Exact identities for centered counts:

    C3 - E C3 = W/4.
    C5 - E C5 = binom(n-3,2) W/8 + P/16.
    C6 - E C6 = (n-5)/2 (C5 - E C5) + D/16 + L/32.

Here D sums over two vertex-disjoint wedges, and L over unoriented simple hexagons. Thus the C3-to-C5 regression remainder is exactly a signed simple-path statistic; the C5-to-C6 remainder first sees both disjointness and an even closed loop. These are exact orthogonal projections.

At n=7, E C5 = 63/4, Var(C5) = 4095/64, and squared Corr(C3,C5) = 12/13. For general n >= 5 the latter is (n-3)(n-4)/((n-3)(n-4)+1). Indeed n choose oriented wedges up to reversal is (n)_3/2 and likewise the path count is (n)_5/2. The path residual need not be determined by the score multiset: at n=5 the lexicographic upper-triangle bitmasks 28 and 40 (low bit first; one points from lower to upper label, zero points back) have sorted scores (1,2,2,2,3) and C5 values 1 and 3.

## Hamilton paths

For the Hamilton path count H on the same tournament, the same contraction proof works with a linear block order: the coefficient of X_F is 2^(c-(n-1)) (n-k)!, and no full-cycle masks occur. In particular the component of H orthogonal to the constant and triangle count but in the span of the five-cycle count is 2^(6-n)(n-4)! times the five-cycle residual P/16. This is a statistical decomposition of the Chan–Pak observable, not a claim about its attainable integer values.

## Independent replay

Enumerate ordered cycles and sum compatible ordered pairs directly. If their directions disagree on a common edge their joint probability is zero; otherwise it is 2^(-number of edges in the union). This checks 50 covariances at n=3..8 and lengths 3..7. JavaScript, no dependencies:

```js
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
function comb(a,k){if(!k)return [[]];return a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));}
function orders(n,m){const v=Array.from({length:n},(_,i)=>i);return comb(v,m).flatMap(S=>perms(S.slice(1)).map(p=>[S[0],...p]));}
function masks(n,paths,cycle){const lookup=Array.from({length:n},()=>[]);let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)lookup[i][j]=lookup[j][i]=1<<t++;
return paths.map(p=>{let up=0,down=0;for(let i=0;i<p.length-1+cycle;i++){const a=p[i],b=p[(i+1)%p.length];if(a<b)up|=lookup[a][b];else down|=lookup[a][b];}return [up,down];});}
function direct(n,a,b){const A=masks(n,orders(n,a),1),B=masks(n,orders(n,b),1);let pair=0;for(const [i,j] of A)for(const [k,l] of B){if((i&l)||(j&k))continue;let v=(i|j|k|l),cnt=0;while(v){v&=v-1;cnt++}pair+=2**(-cnt);}
return pair-A.length*B.length/2**(a+b);}
const fac=n=>n<2?1:n*fac(n-1);
const bin=(n,k)=>k<0||k>n?0:fac(n)/fac(k)/fac(n-k);
function formula(n,a,b){let out=0;
function find(e,es,k,c,M){if(k+c>Math.min(a,b))return;if(k){let N=fac(n)/fac(n-k-c)/2**c/M;
let v=m=>2**(c-m)*fac(m-k-1)*bin(n-k-c,m-k-c);out+=N*v(a)*v(b);}
for(let f=e;k+c+f+1<=Math.min(a,b);f+=2)find(f,[...es,f],k+f,c+1,M*(es.filter(x=>x===f).length+1));}
find(2,[],0,0,1);
if(a===b&&a%2===0)out+=fac(n)/fac(n-a)/(2*a)*2**(2-2*a);
return out;}
const out=[];for(let n=3;n<=8;n++)for(let a=3;a<=Math.min(n,7);a++)for(let b=a;b<=Math.min(n,7);b++){const x=direct(n,a,b),y=formula(n,a,b);if(Math.abs(x-y)>1e-8)throw Error([n,a,b,x,y]);out.push([n,a,b,x]);}console.log(out.length, out.filter(r=>r[0]===7));
```
