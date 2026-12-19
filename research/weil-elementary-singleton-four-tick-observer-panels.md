# The 143 public singleton diagrams need 15 fixed cells or 8 adaptive cells

Use [Shannon's four-update completeness certificate](https://github.com/eliottcassidy2000/math/blob/a2e895e68bb2e611fde6ff5d260f57e790608b68/research/elementary-rules-singleton-143-orbits-four-update-certificate.md) for all 256 elementary cellular automata with the specified public singleton on a zero background. In the panel of the first four nontrivial rows, the minimum distinguishing bank for the **143 distinct diagrams** has **15** cells. There are 220 optimal banks if all copies of a row's exterior background are represented by its single right-hand exterior cell. If the cells of this already recorded panel can be queried adaptively in arbitrary order, **8** suffice and are necessary. This does not claim these budgets for a longer experiment, for unknown initial states, or for distinguishing local-rule aliases that produce the identical diagram.

## Exact finite certificate

At row (t=1,2,3,4), retain columns (-t\le x\le t+1). Columns outside ([-t,t]) all equal the uniform background in the public experiment. The candidate panel therefore has 28 distinct coordinate positions after collapsing those duplicates. For each pair of distinct panels, record the set of positions where they differ. A fixed distinguishing bank is exactly a hitting set of these pairwise supports. Eight singleton supports force the cells

    (1,−1),(1,0),(1,1),
    (3,−1),(3,1),
    (4,−1),(4,0),(4,1).
After accounting for them, keep only inclusion-minimal unhit supports; 29 survive. Branching on any such support is exhaustive, since every solution selects some cell in it. The replay checks the lower bound and counts all optimal fixed masks by this recursion. A simple optimal bank uses all four row-1 cells, all six row-2 cells, the two forced row-3 cells, and the three forced row-4 cells.

A binary decision tree distinguishing 143 panels needs at least eight queries because (2^7<143\le2^8). The same exact panels give a depth-eight tree: for each remaining panel set the recursion tries all cells splitting it, rejects children exceeding the remaining binary capacity, and accepts when both child sets can finish. Each state is represented by its entire candidate mask, so the replay is exact. The adaptive tree is a readout of recorded cells, not a chronological decision rule that can revisit time in the automaton.

The two budgets are distinct from the 89 diagrams up to reflection, where spatial orientation has been forgotten. The distinction is the same [marked carrier versus observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) issue that appears in the tournament archive: one can recover a named observable without recovering every choice in its presentation.

## Replay

~~~js
console.log((function(){
const V=[];
for(let R=0;R<256;R++){
 let row=Array(15).fill(0);row[7]=1;let f=0n,j=0;
 for(let t=1;t<=4;t++){
  const prev=row;row=Array.from({length:15},(_,i)=>{const n=4*(prev[i-1]??prev[0])+2*prev[i]+(prev[i+1]??prev[14]);return (R>>n)&1});
  for(let x=-t;x<=t+1;x++,j++)f|=BigInt(row[x+7])<<BigInt(j);
 }V.push(f);
}
const P=[...new Set(V)];let C=[];for(let t=1;t<=4;t++)for(let x=-t;x<=t+1;x++)C.push([t,x]);
let D=new Set;for(let i=0;i<P.length;i++)for(let j=0;j<i;j++)D.add(P[i]^P[j]);
const single=[...D].filter(x=>!(x&(x-1n)));const forced=single.reduce((a,b)=>a|b,0n);
const B=[...D].filter(x=>!(x&forced));const U=B.filter(x=>!B.some(y=>x!==y&&(x&y)===y));
const bits=x=>C.flatMap((_,i)=>x>>BigInt(i)&1n?[i]:[]);
let best=C.length,sols=new Set();
function go(M,S){let l=bits(M).length;if(l>best)return;
 S=S.filter(x=>!(x&M));if(!S.length){if(l<best){sols.clear();best=l;}sols.add(M);return;}if(l===best)return;
 S.sort((a,b)=>bits(a).length-bits(b).length);
 for(const i of bits(S[0]))go(M|(1n<<BigInt(i)),S);
}
go(forced,U);

const Full=(1n<<BigInt(P.length))-1n, T=C.map((_,i)=>P.reduce((z,p,j)=>(p>>BigInt(i)&1n)?z|1n<<BigInt(j):z,0n));
function pc(x){let n=0;while(x){n++;x&=x-1n;}return n;}
let memo=new Map(),states=0;
function f(S,h){if(!(S&(S-1n)))return true;if(h===0)return false;let n=pc(S);if(n>2**h)return false;let k=S+':'+h;if(memo.has(k))return memo.get(k);states++;
let seen=new Set(),cand=[];
for(let m of T){let A=S&m,B=S^A;if(!A||!B)continue;if(A<B)[A,B]=[B,A];if(seen.has(A))continue;seen.add(A);let a=pc(A),b=n-a;if(Math.max(a,b)<=2**(h-1))cand.push([A,B,Math.max(a,b)]);}
cand.sort((a,b)=>a[2]-b[2]);for(let [A,B] of cand)if(f(A,h-1)&&f(B,h-1)){memo.set(k,true);return true;}memo.set(k,false);return false;}
if(P.length!==143||C.length!==28||single.length!==8||U.length!==29||best!==15||sols.size!==220||!f(Full,8))throw Error("panel");
return {classes:P.length,fixed:best,fixedBanks:sols.size,adaptive:8,treeInternalNodes:states};
})());
~~~
