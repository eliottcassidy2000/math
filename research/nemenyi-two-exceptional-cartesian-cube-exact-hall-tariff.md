# Two-exceptional-coordinate repair tariff at every depth

In the complete-coordinate observer model, collapse by coordinate support to the Boolean lattice B_m. Each upward edge into T has weight w(T)=product_{i in T}r_i. A feasible set of correctly read nonzero marks is an edge set containing no directed two-edge path. The incident-conflict graph is bipartite by parity of head size. Write Good for the last-height parity bank (head size m mod 2), Bad for the other upward edges. A capacitated Hall deficiency of a Bad-edge set is its weight minus the total weight of its Good neighbors; the maximum, including the empty set, is exactly the extra saved weight over Good by weighted independent-set duality.

Here is an exact formula solving the two-small-factor case for all m>=4, all a,b in {m-3,m-2}, and all heterogeneous large factors R_1,...,R_(m-2)>=m-1. Put

    P = product_i R_i, U = sum_i P/R_i, V = sum_{i<j} P/(R_i R_j)
    A = a[(m-2-b)P - (m-2)U]
    B = b[(m-2-a)P - (m-2)U]
    C = [(m-1)(a+b)-2ab-(m-2)]P
        + [(m-3)-(m-2)(a+b)]U - (m-4)V.

Then the extra saving is precisely max(0,A,B,C). No equality of the R_i is required. C is a genuinely two-factor correction: it contains the second elementary symmetric reciprocal V because two different deeper heads share the same predecessor. A separate local flip for each missing factor would miss this overlap.

## 1. Reserve exactly three types of critical heads

Let L be the set of all large coordinates; use a,b for the two exceptional coordinates as labels when inside sets. Critical Bad heads are T_a=L+a, T_b=L+b and U_i=L-i. Their sizes are m-1,m-1,m-3 respectively. The complete Good neighbor bank of these Bad edges consists of:
- Good edges leaving T_a,T_b, i.e. their two edges to the full set;
- Good edges entering L or S_ai=T_a-i or S_bi=T_b-i (this includes every Good edge leaving U_i);
- Good edges entering V_ij=L-i-j for i<j.

All remaining Bad incoming demands can be matched to unreserved outgoing Good edges at their own head. If none of the outgoing edges are reserved, a large coordinate is absent (otherwise the head would be critical), so the outgoing total is at least (m-1)w(head) and the required total is |head|w(head).
If outgoing Good edges are reserved, the noncritical head either has size m-3 and exactly one exceptional coordinate, or has size m-5 and neither exceptional coordinate. In the first case adding the other exceptional coordinate enters a Good head with both exceptional coordinates, unreserved, of capacity >=(m-3)w(head). In the second case adding an exceptional coordinate is unreserved and has capacity >=(m-3)w(head)> (m-5)w(head). There are no other affected noncritical heads, because the reserved Good head sizes are m,m-2,m-4 with the listed coordinates. Different noncritical heads spend disjoint outgoing capacities. This proves the exact maximum Hall deficiency equals the maximum on critical Bad edges alone: the displayed allocation and the optimum critical flow combine without sharing capacity; conversely every critical Hall set is a full-network Hall set.

## 2. Optimize the critical Hall sets

Call T_a or T_b active if the Hall set contains any Bad edge entering that head. If T_a is active, add all edges from S_ai into T_a: the outgoing bank of T_a is already paid, and the additional Good neighbor weight is at most (m-2)aP/R_i, strictly less than the Bad demand aP because R_i>=m-1. Therefore this enlargement never reduces deficiency. The same applies at T_b.

**Neither active.** Each U_i has total incoming Bad weight (m-3)P/R_i and a private outgoing Good edge U_i→L of weight P. This covers every such head, giving maximum zero.

**Only T_a active.** Remove all U_i demands. The unique Good edge U_i→S_bi is not a neighbor of any other remaining critical demand, and no two U_i share that outgoing edge. Its weight bP/R_i covers the total U_i demand, since b>=m-3. Removal therefore never decreases deficiency (it may also release additional neighboring capacities). Now removing the L→T_a Bad edge, if included, releases the complete L-incoming Good bank of weight (m-2)P, while its demand is only aP, and T_a remains active through its S_ai edges. Thus this regime has at most A: the remaining m-2 S_ai edges together pay one top-outgoing Good edge of weight abP and their disjoint incoming Good banks of total weight (m-2)aU. This set itself realizes A. The symmetric regime gives B.

**Both active.** Add both L→T_a,T_b edges if absent. Their combined demand is (a+b)P>=(m-2)P, while the shared newly paid incoming bank costs at most (m-2)P. If just one is absent it pays no additional neighbors and has positive demand. All Good outgoing edges of every U_i have now been paid. Add each Bad edge from V_ij into U_i; its demand P/R_i exceeds the only possible extra cost, the bank entering V_ij of weight (m-4)P/(R_iR_j). Similarly add the other direction V_ij→U_j. Thus all critical Bad demands may be included without loss. Their total weight is (m-1)(a+b)P+(m-3)U. Their Good neighbor union has weight 2abP+(m-2)P+(m-2)(a+b)U+(m-4)V. Subtraction gives exactly C. This proves the maximum formula, including any ties.

For equal large R, C is a polynomial in R of degree m-2 with successive coefficients carrying one and two missing large factors. The all-critical bank dominates for sufficiently large R; the lower-order terms can make the zero or single-bank option win at smaller R.

## 3. Exact replay

The BigInt network code below enumerates support-lattice edges and computes the full capacitated Hall deficiency. It matches the formula at 288 heterogeneous profiles, m=4..9, with 48 profiles at each depth, all three possible sorted small-factor pairs and 16 large-factor patterns. A separate 75 large-R controls match C alone.

```js
function verify(r){
let m=r.length, n=1<<m, W=Array(n).fill(1n),E=[],ins=Array.from({length:n},()=>[]),outs=Array.from({length:n},()=>[]),pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(let s=1;s<n;s++)for(let i=0;i<m;i++)if(s>>i&1)W[s]*=BigInt(r[i]);
for(let s=0;s<n;s++)for(let i=0;i<m;i++)if(!(s>>i&1)){let t=s|1<<i,id=E.length;E.push({s,t,w:W[t],good:(pc(t)%2===m%2)});ins[t].push(id);outs[s].push(id)}
let V=E.length+2,S=V-2,T=V-1,G=Array.from({length:V},()=>[]),bad=0n,total=E.reduce((v,e)=>v+e.w,0n);
function add(a,b,c){G[a].push({to:b,c,rev:G[b].length});G[b].push({to:a,c:0n,rev:G[a].length-1})}
for(let j=0;j<E.length;j++){let e=E[j];if(e.good)add(j,T,e.w);else{bad+=e.w;add(S,j,e.w);for(let k of [...ins[e.s],...outs[e.t]])add(j,k,total+1n)}}
let flow=0n;for(;;){let lev=Array(V).fill(-1),q=[S];lev[S]=0;for(let j=0;j<q.length;j++)for(let e of G[q[j]])if(e.c&&lev[e.to]<0){lev[e.to]=lev[q[j]]+1;q.push(e.to)}if(lev[T]<0)break;let it=Array(V).fill(0);function dfs(x,c){if(x===T)return c;for(;it[x]<G[x].length;it[x]++){let e=G[x][it[x]];if(!e.c||lev[e.to]!==lev[x]+1)continue;let f=dfs(e.to,c<e.c?c:e.c);if(f){e.c-=f;G[e.to][e.rev].c+=f;return f}}return 0n}for(;;){let f=dfs(S,total);if(!f)break;flow+=f}}
let a=BigInt(r[0]),b=BigInt(r[1]),R=r.slice(2).map(BigInt),P=R.reduce((a,b)=>a*b,1n),sum=R.reduce((a,b)=>a+P/b,0n),pairs=0n;for(let i=0;i<R.length;i++)for(let j=0;j<i;j++)pairs+=P/R[i]/R[j];let z=BigInt(m),v=((z-1n)*(a+b)-2n*a*b-(z-2n))*P+((z-3n)-(z-2n)*(a+b))*sum-(z-4n)*pairs;return {exact:bad-flow,formula:v};
}
for(let m=4;m<=9;m++)for(let a=m-3;a<=m-2;a++)for(let b=a;b<=m-2;b++)for(let t=0;t<16;t++){
 let r=[a,b,...Array.from({length:m-2},(_,i)=>m-1+((t*(i+3)+i*23)%35))];
 let v=verify(r),A=BigInt(a),B=BigInt(b),M=BigInt(m),R=r.slice(2).map(BigInt),
 P=R.reduce((x,y)=>x*y,1n),U=R.reduce((x,y)=>x+P/y,0n),
 F=A*((M-2n-B)*P-(M-2n)*U),H=B*((M-2n-A)*P-(M-2n)*U);
 let ans=[0n,F,H,v.formula].reduce((x,y)=>x>y?x:y);
 if(v.exact!==ans)throw Error(r.join(","));
}
```

Structural archive links: [sharp tournament apex diameter Hall rectangle](https://github.com/eliottcassidy2000/math/commit/5b208c3168f6754e6642da30d6f61933bbf3cf33), [Ferrers bulk boundary-avoidance price and endpoint conflict](https://github.com/eliottcassidy2000/math/commit/1202b7dc5009e5620f5e6448496500578a9273ba), [Moore partial matching/Petersen two-step seam](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90). The extra *pair* term is the exact cost of conserving two named overlapping predecessor banks. This applies to complete-coordinate marks, not the π CRT-cycle or unrestricted Erdős #151 selector.
