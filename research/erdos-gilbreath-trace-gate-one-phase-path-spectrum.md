# Primitive trace gates reduce to one phase, but degree does not determine the path rate

For spatial period q=2^m−1, let α be a primitive element of F_(2^m), let c≠0, and initialize the binary lane by b(i)=Tr(c α^i). Put γ=1+α. There is an exact reduction of the [general periodic path-rate problem](https://github.com/eliottcassidy2000/math/blob/ae7bdcf9d0875fe64a3ca9e6d9297c56131e03f1/research/littlewood-gilbreath-periodic-gate-exact-path-rates.md) to **q vertices and two outgoing edges per vertex**, independent of the time period. The compulsory visits can have different asymptotic rates even for the same q and the same trace recurrence degree: for m=5 the exact rates are **1/5, 1/4 and 2/7**. These are path charges, not claimed exact cooling rates of the nonlinear height lane.

## Collapse the time and spatial phases

After t applications of the XOR rule the lane is b_t(i)=Tr(c γ^t α^i), by additivity of trace. The child site h reads the gate b_t(h+1). A forward path leaves the next child at h or h−1. At such a gate, record u=c γ^t α^(h+1). The visit costs Tr(u), and the next recorded phase is either γu or (γ/α)u. This is the claimed graph on the nonzero field elements. All phases arise by varying the spatial start. Its multiplier exponents differ by 1 modulo q, so they generate the whole cyclic group and the directed graph is strongly connected. The least cycle mean is exactly the asymptotic least visit rate. The rate is unchanged by fixing the final spatial residue: append a steering segment of q−1 steps to an optimal shorter path, which gives each possible shift 0,…,q−1 and has bounded cost.

Replacing α by α^(-1) interchanges the two multipliers, so reciprocal primitive polynomials give the same graph and rate. Frobenius conjugation also preserves weights and transitions.

## Any m consecutive visited phases form a basis

Along a path the first m phases are u_j=u_0 γ^j α^(−l_j), 0≤j<m, where l_0=0 and each increment l_(j+1)−l_j is 0 or 1. Multiply all phases by α^(l_(m−1))/u_0. They become evaluations at α of

    P_j(X) = (1+X)^j X^(l_(m−1)−l_j).

Each has degree ≤m−1, and their orders of vanishing at X=1 are the distinct integers j. They therefore form a basis: in a nonempty linear combination the least vanishing order cannot cancel. Evaluation at a degree-m element is injective on polynomials of degree below m. Thus the original m phases are a basis too. Since trace is a nonzero linear functional, no m consecutive visits can all be zero. This recovers the [recurrence-length first-drop bound](https://github.com/eliottcassidy2000/math/blob/036ebd3d94f30adb700dc0955e78b8647c347a25/research/gilbreath-periodic-gate-linear-complexity-sharp-first-drop.md) directly on arbitrary paths. It also gives the rate lower bound 1/m, which need not be attained.

## Exact finite-field census

Counts here are monic primitive polynomials over F_2, without identifying reciprocals. Integer p encodes a polynomial by its coefficient bits, including the leading bit. At m=5 the polynomial pairs {55,59}, {47,61}, {37,41} give rates 1/5, 1/4, 2/7 respectively; in all six examples γ has order 31, so even matching the full time period does not erase the discrepancy.

| m | Rate (number of polynomials) |
|---|---|
| 2 | 1/2 (1) |
| 3 | 1/3 (2) |
| 4 | 1/4 (2) |
| 5 | 1/5 (2), 1/4 (2), 2/7 (2) |
| 6 | 2/9 (2), 1/4 (2), 6/23 (2) |
| 7 | 1/7 (4), 1/5 (2), 4/19 (2), 7/31 (2), 5/22 (2), 3/13 (2), 1/4 (2), 3/11 (2) |
| 8 | 4/21 (2), 1/5 (2), 7/31 (4), 3/13 (2), 4/17 (2), 7/29 (2), 8/33 (2) |

The code proposes a rational mean, verifies a potential inequality on every edge for the lower bound, and detects a cycle of equality edges for the upper bound. It recognizes primitive polynomials by testing whether the residue class of X visits every nonzero residue exactly once before returning to 1: the hypothesis itself makes every nonzero residue a unit, so the quotient is a field. The result is a finite trace-gate calculation and does not assume that the actual prime lane supplies such gates.

```js
function check(m,p){
 const q=(1<<m)-1,xt=x=>{x<<=1;return x>>m?x^p:x;};
 const vals=[],log=new Map();let x=1;for(let k=0;k<q;k++){if(log.has(x))return null;vals.push(x);log.set(x,k);x=xt(x);}if(x!==1)return null;
 const gamma=log.get(3),jump=[gamma,(gamma+q-1)%q];
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a=xt(a);}return z;};
 const trace=x=>{let r=0;for(let k=0;k<m;k++){r^=x;x=mul(x,x);}if(r!==0&&r!==1)throw Error("trace");return r;};
 const Tr=vals.map(trace);
 const D=[new Int16Array(q)];for(let k=1;k<=q;k++){const u=D[k-1];D.push(Int16Array.from(u,(_,j)=>Math.min(...jump.map(g=>{const i=(j+q-g)%q;return u[i]+Tr[i]}))));}
 let num=1,den=1;
 for(let j=0;j<q;j++){let v=0,w=1;for(let k=0;k<q;k++){const a=D[q][j]-D[k][j],b=q-k;if(a*w>v*b){v=a;w=b;}}if(v*den<num*w){num=v;den=w;}}
 const gcd=(a,b)=>b?gcd(b,a%b):a,t=gcd(num,den);
 num/=t;den/=t;
 let h=Array(q).fill(0);
 for(let i=0;i<q;i++){const v=h.slice();for(let u=0;u<q;u++)for(const g of jump){const w=(u+g)%q;v[w]=Math.min(v[w],h[u]+den*Tr[u]-num);}
 if(i===q-1 && v.some((y,j)=>y!==h[j]))throw Error('negative cycle');h=v;}
 const indeg=Array(q).fill(0),A=Tr.map((b,u)=>jump.map(s=>(u+s)%q).filter(v=>den*b-num+h[u]===h[v]));
 for(const e of A)for(const v of e)indeg[v]++;
 const Q=[];for(let u=0;u<q;u++)if(!indeg[u])Q.push(u);
 for(let j=0;j<Q.length;j++)for(const v of A[Q[j]])if(!--indeg[v])Q.push(v);
 if(Q.length===q)throw Error('no equality cycle');
 return {m,p,gamma,rate:[num,den],primitivePhase:gcd(gamma,q)===1};
}

let table=[];
for(let m=2;m<=8;m++){
 const counts={};
 for(let p=(1<<m)+1;p<(1<<(m+1));p+=2){const r=check(m,p);if(r){const k=r.rate.join('/');counts[k]=(counts[k]||0)+1;}}
 table.push({m,counts});
}
console.log(JSON.stringify(table));
```
