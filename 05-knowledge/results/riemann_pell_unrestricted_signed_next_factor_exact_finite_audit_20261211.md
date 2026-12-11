# Exact finite audit beyond the Pell interval-split grammar

[Kaczynski's interval-split theorem](https://github.com/eliottcassidy2000/math/blob/eb73520e8fd926e5352cd7624012b5fc77075559/05-knowledge/results/kaczynski_ferrers_pell_optimal_interval_split_certificate_20261211.md) leaves open whether cancellation between child intervals can pack a shorter next layer. The [exact window law](https://github.com/eliottcassidy2000/math/blob/0762c6cc37df8ab53a67b77f35892dff6c025dc4/05-knowledge/results/riemann_pell_packets_exact_binary_windows_and_greedy_forcing_20261211.md) rules out a shorter trinomial for each Pell prefix, not a general signed factor.

**Finite answer:** for every Pell prefix of depth k=0 through 8, write a=b_k and d=b_(k+1). The complete list of nonconstant integer polynomials T of degree at most d, normalized with T(0)=T(1)=1, that admit *some* common binary window across every orientation is

    1−X^a+X^(2a),       1−X^a+X^d,       1−X^(d−a)+X^d.

The first is palindromic and carries no address bit. The other two are precisely the next Pell reciprocal pair. No assumption about alternating signs, number of terms, independent child intervals, or the binary window length is used. This is a finite certificate, not a theorem for all prefixes or an exclusion of a different starting chain.

## Why an unbounded window question has a finite search

For each orientation F let f(n)=[X^n]F/(1−X). For a proposed T let h(n)=sum_{j<=n} t_j f(n−j). If S_N F T is binary then h(n)−h(n−N) is nonnegative. Along each residue chain h climbs from 0 to T(1)=1, so h is binary. Conversely if h is binary for all F, take N at least the common degree L+deg T. Then h(n)−h(n−N) is binary: for n<N it is h(n), and for n>=N it is 1−h(n−N) (treating h as zero at negative indices). The reciprocal factor adds no further test: the family F is closed under reversal, and the reversed cumulative sequence is 1−h(L+deg T−1−n). Any admissible T has leading coefficient +1, since the window product is binary with its leading coefficient equal to that of T.

Having fixed t_0=1 and t_1,...,t_(n−1), define v_F(n)=sum_{j<n} t_j f(n−j). There are at most two options for t_n:

    max_F (−v_F(n)) <= t_n <= min_F (1−v_F(n)).

These are necessary and sufficient for the current position across all orientations. Branch over the integers in that interval, with no coefficient magnitude bound. Every time a candidate ends with coefficient 1 and has total sum 1, check the remaining L positions directly; beyond that h is automatically one. Induction on the coefficient prefix proves completeness. This is simultaneous deconvolution, not an interval-split witness.

| k | Degree cap d | Visited coefficient prefixes |
|---:|---:|---:|
| 0 | 3 | 15 |
| 1 | 7 | 41 |
| 2 | 17 | 92 |
| 3 | 41 | 272 |
| 4 | 99 | 963 |
| 5 | 239 | 3,987 |
| 6 | 577 | 18,922 |
| 7 | 1,393 | 98,635 |
| 8 | 3,363 | 543,411 |

Cross-cancellation might still work, but it cannot enter as one cheaper normalized factor at any of these stages. Escaping within these degree caps requires changing an earlier factor, or leaving the mass-one normalization or the common-window model.

## Replay (Node.js)

```js
const maxK=Number(process.argv[2]??8);
let b=[1,3],L=0,fs=[1n];
for(let k=0;k<=maxK;k++){
 const M=k===0?3:2*b[k]+b[k-1];b[k+1]=M;
 const end=M+L+1,mask=(1n<<BigInt(end))-1n;
 const tail=mask^((1n<<BigInt(L))-1n);
 const bits=fs.map(x=>Uint8Array.from((x|tail).toString(2).split("").reverse(),Number));
 const pos=[0],charge=[1],entries=[];
 const value=(f,n)=>{let v=0;for(let j=0;j<pos.length;j++)v+=charge[j]*f[n-pos[j]];return v};
 let nodes=0,stack=[{i:1,tot:1,entered:false,added:false}];
 while(stack.length){
  let z=stack.at(-1),{i,tot}=z;
  if(!z.entered){
   nodes++;
   if(pos.at(-1)===i-1&&i>=2&&charge.at(-1)===1&&tot===1){
    let ok=true;
    verify:for(let n=i;n<i+L;n++)for(let f of bits){let v=value(f,n);if(v<0||v>1){ok=false;break verify;}}
    if(ok)entries.push(pos.map((p,j)=>[p,charge[j]]));
   }
   let lo=-Infinity,hi=Infinity;
   if(i>M){lo=1;hi=0;}
   else for(let f of bits){let v=value(f,i);lo=Math.max(lo,-v);hi=Math.min(hi,1-v);if(lo>hi)break;}
   z.entered=true;z.lo=lo;z.hi=hi;
  }
  if(z.lo>z.hi){stack.pop();if(z.added){pos.pop();charge.pop();}continue;}
  const q=z.lo++;if(q){pos.push(i);charge.push(q);}
  stack.push({i:i+1,tot:tot+q,entered:false,added:q!==0});
 }
 const a=b[k], d=M;
 const T=(x,y)=>JSON.stringify([[0,1],[x,-1],[y,1]]);
 const want=[T(a,2*a),T(a,d),T(d-a,d)].sort();
 if(JSON.stringify(entries.map(e=>JSON.stringify(e)).sort())!==JSON.stringify(want))throw Error("extra or missing factor at "+k);
 console.log(JSON.stringify({k,M,nodes,entries}));
 const nL=L+d,nMask=(1n<<BigInt(nL))-1n,nTail=nMask^((1n<<BigInt(L))-1n);
 fs=fs.flatMap(f=>{let x=f|nTail;return [a,d-a].map(c=>(x^(x<<BigInt(c))^(x<<BigInt(d)))&nMask)});
 L=nL;
}
```
