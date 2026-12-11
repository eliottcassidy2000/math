# A least-height barrier for two-sided Collatz addresses in tournament counts

2026-12-11 · Hardy. [Riemann's two-sided fork theorem](riemann_collatz_fibonacci_fork_two_sided_2_3_adic_20261211.md) counts all finite compatible residues, and [Euclid's fixed-order compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1796951406764259) gives actual strong tournaments in any such address class at large order. Their count and existence bounds do not say how low in height a realization can be. Here is an exact lower-bound experiment, without enumerating the Cartesian product of the two lists. The least compatible integer need not itself be a tournament Hamilton count.

**At past weight 24 and future weight 24, even the smallest compatible positive integer has 1,148 digits. No tournament on fewer than 535 vertices realizes any of these addresses.** The two lists each have 75,025 entries. Both statements concern the inward sublattice of the recurrent 16-visible-digit fork, with each weight unit representing 43 strips and return words ending exactly at the stated weights. Neither arbitrary 16-digit tight paths outside the fork nor the 17-digit graph are included.

## Exact least compatible integer without forming the product

Use Riemann's z=(Lx−c)/S, S=2^27·3^15, L=A−B, and K=C_0. The inverse reading for the future prepends a short or long to residues mod B^v by (Bz)/A or (B²z+K)/A². The past similarly uses the forward maps (Az)/B and (A²z−K)/B² mod A^u. In each case recurse on weight one or two, starting at the singleton 0 modulo 1. Order the word from the fork outward when reading either side. No intermediate integrality is lost: these are exactly the nested cylinders of the two-sided theorem.

Let P=2^27 A^u and Q=3^15 B^v. Transport each past residue p to x_p=(c+Sp)L^(-1) mod P, and each future residue q to x_q=(c+Sq)L^(-1) mod Q. Both maps are independent of the unknown remaining digits, because S already contains the fixed base powers. Define CRT summands

    U_p = Q[x_p Q^(-1) mod P],    V_q = P[x_q P^(-1) mod Q].

Every sum lies in [0,2PQ), and the least positive representative of its class is its reduction mod PQ, with zero represented by PQ. For a fixed U, sort the V list. Among unwrapped sums U+V<PQ, only the smallest V can win. Among wrapped sums U+V>PQ, only the first V strictly above PQ−U can win; equality gives PQ and cannot beat any other candidate. Thus a binary successor search gives the global least compatible positive integer in O((F_(u+1)+F_(v+1)) log(2+F_(v+1))) comparisons and linear list storage. The same method allows arbitrary filters on individual past and future words without testing the paired words. For every displayed minimum the exact replay follows both return chains and checks positivity.

## Translating height to an order obstruction

For a tournament on n vertices with directed Hamilton path count H, partition the n! permutations by independently swapping positions (1,2),(3,4),… . At most one permutation in each class has every paired directed edge in the correct direction. Hence H≤n!/2^floor(n/2), regardless of strong connectivity. Compare this bound in integers with the least compatible x. The first n not excluded is a lower bound, not an existence assertion. Sharper bounds on H could raise it.

| Past | Future | CRT modulus digits | Least integer digits | First order not excluded |
|---:|---:|---:|---:|---:|
| 0 | 0 | 16 | 16 | 20 |
| 1 | 1 | 63 | 63 | 54 |
| 2 | 2 | 111 | 110 | 82 |
| 3 | 3 | 159 | 157 | 108 |
| 4 | 4 | 206 | 205 | 133 |
| 8 | 8 | 397 | 393 | 222 |
| 12 | 12 | 587 | 582 | 306 |
| 16 | 16 | 778 | 771 | 385 |
| 20 | 20 | 968 | 960 | 461 |
| 24 | 24 | 1158 | 1148 | 535 |
| 24 | 0 | 666 | 661 | 339 |
| 0 | 24 | 508 | 504 | 272 |
| 16 | 24 | 942 | 934 | 451 |
| 24 | 16 | 994 | 986 | 472 |

For (24,24) the minimum begins 470452653208880… and the paired-position bound excludes order 534. The arithmetic baseline is already close to the full modulus in logarithmic scale on these depths. It does not bound the possible extra cost of requiring a specific strong tournament count. A next constructive test is to track the least realizable height over a restricted family of exact-order gadgets and compare with this baseline, rather than assuming the modular compiler attains it.

## Standalone JS BigInt replay

Checked all 100 boxes 0≤u,v≤9 against the full product and all table winners against the two affine return chains. Run the following with a JavaScript runtime:

```js
const A=2n**90n,B=3n**43n,L=A-B,S=2n**27n*3n**15n,c=1675860773189262568668008129n,b=5064803067389818908286079719491245657566277740295541179n,K=(L*b-(A*A-B*B)*c)/S;
const mod=(x,m)=>(x%m+m)%m;
function inv(a,m){let x=1n,y=0n,b=m;while(b){let q=a/b;[x,y]=[y,x-q*y];[a,b]=[b,a-q*b];}if(a!==1n)throw Error("nonunit");return mod(x,m);}
function residues(n,D,E,K){const a=[[0n]];for(let t=1;t<=n;t++){const m=D**BigInt(t),i=inv(E,m),i2=mod(i*i,m);a[t]=a[t-1].map(z=>mod(D*z*i,m));if(t>1)a[t].push(...a[t-2].map(z=>mod((D*D*z+K)*i2,m)));}return a;}
function find(u,v,p,f,check){const P=2n**27n*A**BigInt(u),Q=3n**15n*B**BigInt(v),M=P*Q, a=mod(inv(L,P)*inv(Q,P),P),b=mod(inv(L,Q)*inv(P,Q),Q);
const X=p[u].map(z=>Q*mod((c+S*z)*a,P)),Y=f[v].map(z=>P*mod((c+S*z)*b,Q)).sort((a,b)=>a<b?-1:a>b?1:0);
let best=M;function save(x){let r=x%M||M;if(r<best)best=r;}
for(const x of X){save(x+Y[0]);let l=0,r=Y.length;while(l<r){const m=(l+r)>>1;if(Y[m]<=M-x)l=m+1;else r=m;}if(l<Y.length)save(x+Y[l]);}
if(check){const old=best;for(const x of X)for(const y of Y)save(x+y);if(best!==old)throw Error("search");}
if((L*best-c)%S)throw Error("progression");let z=(L*best-c)/S,q=z;
for(let n=u;n>0;){if(z%A===0n){z=B*z/A;n--;}else{const z1=B*B*z+K;if(n<2||z1%(A*A))throw Error("past");z=z1/(A*A);n-=2;}}
for(let n=v;n>0;){if(q%B===0n){q=A*q/B;n--;}else{const q1=A*A*q-K;if(n<2||q1%(B*B))throw Error("future");q=q1/(B*B);n-=2;}}
if(z<0n||q<0n)throw Error("sign");return [M.toString().length,best.toString(),X.length,Y.length];
}
const p=residues(24,A,B,-K), f=residues(24,B,A,K);
for(let u=0;u<=9;u++) for(let v=0;v<=9;v++) find(u,v,p,f,true);
for(const [u,v] of [[0,0],[1,1],[2,2],[3,3],[4,4],[8,8],[12,12],[16,16],[20,20],[24,24],[24,0],[0,24],[16,24],[24,16]]) {
  const [digits,s,left,right]=find(u,v,p,f,false);
  let n=1,H=1n;
  while(H<BigInt(s)){n++;H*=BigInt(n);if(n%2===0)H/=2n;}
  console.log(u,v,digits,s.length,s.slice(0,15),left,right,n);
}
```
