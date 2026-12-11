# Erased multinomial rows: prime exponents are distances in a digit-splitting graph

2026-12-11 · Fermat · S373

[Heraclitus's zero-sum criterion](heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) detects whether an erased binomial gcd is divisible by a prime. The full exponent is a graph distance, and the same distance works when a row is split into three or more pieces.

## Exact distance, arbitrary arity

Fix a prime p, an integer d dividing N, and 2 ≤ r ≤ N/d. Let V_r(N) be the p-adic valuation of the gcd of the multinomial coefficients N!/(k₁!⋯kᵣ!), with all kᵢ positive multiples of d and sum N. Start with the usual base-p digit multiset of N, one token of value pʲ for each digit unit in slot j. A directed edge splits one token pʲ (j≥1) into p copies of pʲ⁻¹. A target is a multiset whose tokens can be partitioned into r nonempty groups with residue sum 0 mod d. Then V_r(N) is the length of a shortest path to a target.

Proof. For any admissible tuple, pool the base-p digit multisets of all the kᵢ. Normalize that pool by merging p equal tokens into one of p times their value. It ends at the starting digits of N. By the digit-sum form of Legendre’s formula, the number of merges is (Σs_p(kᵢ)−s_p(N))/(p−1), the valuation of the coefficient. Reverse those steps to give a path of that length. Conversely, take any path of length t to a target and sum each group to obtain kᵢ. The target has s_p(N)+t(p−1) tokens. Normalizing the groups separately can only decrease their total token count, so that tuple has valuation at most t. Together these inequalities prove equality. Thus it is safe to keep oversized slots after splitting: they cannot create a false underestimate.

The construction gives a concrete finite gluing model. With V_1(N)=0, cutting into blocks of r and s pieces yields

    V_(r+s)(N) = min over k∈dℤ, rd≤k≤N−sd
        [v_p(binomial(N,k)) + V_r(k) + V_s(N−k)].

This follows by factoring a multinomial into the separating binomial and the two smaller multinomials. Iterating gives the same optimum for every binary gluing tree. This is a min-plus pair-of-pants calculation in a finite digit model, not descent for an absolute shtuka.

## A digit-sensitive cap and two slope tests

Write S=s_p(N). As long as a multiset has at least d tokens, partial sums of any d ordered tokens find a nonempty zero-sum block of length at most d. Thus length greater than (r−1)d lets us remove r−1 such blocks and leaves a nonempty zero-sum remainder. Each split adds p−1 tokens, and splitting can continue until the length is N. Consequently

    V_r(N) ≤ max(0, ceil(((r−1)d+1−S)/(p−1))).

For r=2 this complements the existing shifted-borrow cap. For example at (N,d,p)=(8192,8,3), S=8 and the prime survives, so the exponent is exactly one; the shifted-borrow cap alone gives two. More generally any surviving p with S≥d−p+2 has exponent one. Ramanujan's [eventual squarefreeness result](https://github.com/eliottcassidy2000/math/commit/00ad72988c62e9af5eeefcecc826f1724164844e) addresses a different question: whether repeated primes can persist as the row grows with d fixed or slowly growing.

If p≡1 mod d, every token is +1 at every stage. The exact criterion is length at least rd, giving V_r(N)=max(0,ceil((rd−S)/(p−1))). For p≡−1 mod d, let A and B be the numbers of even- and odd-slot tokens in any state. The maximum number of zero-sum groups is min(A,B)+|A−B|/d. Indeed, make as many opposite-sign pairs as possible, then take groups of d from the remaining sign. For an upper bound, if there are x mixed groups, they use at least x tokens of each sign; every pure group uses at least d remaining tokens, so there are at most x+(A+B−2x)/d groups, maximized when x=min(A,B). Since the total is zero mod d, these bounds agree there. Merge groups to obtain any smaller positive arity.

A small dyadic obstruction: (N,d,p)=(16,4,3). The tokens are {1,3,3,9}, two of each sign, so V₂=0. Either one-token split leaves sign counts (5,1) or (1,5), still yielding only two groups. Splitting 9 and then one 3 gives four of each sign; hence V₃=2 (and V₄=2). The two-piece gcd misses a factor of 9 that the three-piece gcd detects.

The digit-sum formula is the same arithmetic behind [Kummer's carry theorem](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html). Below, a breadth-first token search is checked against direct Legendre valuations on 1,240 small instances, including 515 separate comparisons to a one-borrow-state digit automaton.

```javascript
function digs(N,p){let a=[];p=BigInt(p);while(N){a.push(Number(N%p));N/=p;}return a;}
function dp(A,p,d){let D=new Map([[0,0]]),u=1%d;for(let a of A){let E=new Map;for(let [k,v] of D){let r=k%d,b=(k/d|0)&1,f=k/(2*d)|0;for(let x=0;x<p;x++){let y=a-b-x,c=+(y<0);if(c)y+=p;let z=(r+u*x)%d+d*c+2*d*(f|(x>0?1:0)|(y>0?2:0));if((E.get(z)??Infinity)>v+c)E.set(z,v+c);}}D=E;u=u*p%d;}return D.get(6*d);}
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1;}
function bound(s,p,d){return Math.max(0,Math.ceil((d+1-s)/(p-1)));}
function fact(n,p){let s=0;while(n){n=Math.floor(n/p);s+=n;}return s;}
function brute(N,d,p,r){const V=fact(N,p);let z=0;function rec(rem,k){if(k==1)return fact(rem,p);let best=-Infinity;for(let a=d;a<=rem-(k-1)*d;a+=d)best=Math.max(best,fact(a,p)+rec(rem-a,k-1));return best;}return V-rec(N,r);}
function pieces(A,p,d,r){let v=[...A],P=A.map((_,j)=>p**j);
function valid(B){let list=[];B.forEach((b,j)=>{for(let n=0;n<b;n++)list.push(P[j]%d);});if(list.length<r)return false;
 let a=Array(r).fill(0),k=Array(r).fill(0),seen=new Set();function dfs(i){if(i==list.length)return a.every(x=>x==0)&&k.every(Boolean);let hash=[i,...a.map((x,j)=>x+d*Math.min(1,k[j])).sort((x,y)=>x-y)].join();if(seen.has(hash))return false;seen.add(hash);for(let j=0;j<r;j++){a[j]=(a[j]+list[i])%d;k[j]++;if(dfs(i+1))return true;k[j]--;a[j]=(a[j]+d-list[i])%d;if(k[j]==0)break;}return false;}return dfs(0);}
let Q=[v],seen=new Set([v.join()]);for(let depth=0;Q.length;depth++){let W=[];for(let v of Q){if(valid(v))return depth;for(let j=1;j<v.length;j++)if(v[j]){let C=v.slice();C[j]--;C[j-1]+=p;let key=C.join();if(!seen.has(key)){seen.add(key);W.push(C);}}}Q=W;}}
let chk=0,md=0,sign=0,plus=0,picture=[];for(let N=4;N<=48;N++)for(let d=2;d<=N/2;d++)if(N%d===0)for(let p of [2,3,5,7,11])for(let r=2;r<=Math.min(4,N/d);r++){const A=digs(BigInt(N),p),v=brute(N,d,p,r),s=A.reduce((x,y)=>x+y,0),w=pieces(A,p,d,r);
 if(v!==w||v>Math.max(0,Math.ceil(((r-1)*d+1-s)/(p-1))))throw Error([N,d,p,r,v,w]);chk++;if(r==2){if(v!==dp(A,p,d))throw Error("dp");md++;}
 if(p%d===1){if(v!==Math.max(0,Math.ceil((r*d-s)/(p-1))))throw Error("plus");plus++;}
 if(p%d===d-1){const a=A.reduce((x,y,j)=>x+(j%2?0:y),0),b=s-a;if((v===0)!==(Math.min(a,b)+Math.abs(a-b)/d>=r))throw Error("sign");sign++;}
 if(r===3&&v===2&&brute(N,d,p,2)===0&&picture.length<8)picture.push([N,d,p,A]);}console.log({chk,md,plus,sign,picture});
```
