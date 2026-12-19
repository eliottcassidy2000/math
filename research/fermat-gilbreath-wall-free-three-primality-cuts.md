# Three named primality checks certify the finite wall without wall colors

December 19, 2026. Replace the fixed wheel in the [six-cut certificate](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md) by exact **pointwise primality**. On its same 8,192-gap mod-8 panel with cap 36, the unique optimal bank of primality checks among cuts 1–30 is **{10,19,22}**, with cost three. Cuts mean the number of appends starting at 3. Among cuts 1–21, the minimum is four; cut 22 first makes three possible. Among cuts 1–9, the two optimal four-check banks are {3,5,7,8} and {4,5,7,8}. Unlike the [eleven-divisibility-predicate result](https://github.com/eliottcassidy2000/math/blob/dbb9be813590dcbca95bb7aa04cba48ae1d3aaf1/research/gilbreath-wall-free-eleven-individual-wheel-predicates.md), an endpoint primality test counts as one entire test here. It is not a unit-cost wheel division.

The remaining inputs are exactly those of the six-cut certificate: positive half-gaps bounded by 36, their measured residues and the off-wall colors through depth 64. No wall color or extra exact source read is used. The full depth-64 off-wall reset is unchanged and needs no tests. This is not a proof about unlimited prime tapes, and no claim is made about fewer check sites if cuts beyond 30 or other input types are allowed.

## Exact proof by two backward acceptance sets

Let q_n = 3 + 2 times the sum of the first n candidate half-gaps. It is never supplied to the verifier. At a selected cut n, the tape survives only when its reconstructed q_n is prime. Trial division is exact here: q_n ≤ 2163 for n ≤ 30, so at worst trial divisors through 46 are tested. This condition is primality at named positions, not consecutiveness.

Build all forward-reachable right diagonals with the old absolute-difference update, matching the actual residue at every supplied position only. Each state also retains one bit indicating whether an integer wall value above one occurred. Build two backward accepted sets on this graph.

* Upper certificate: accept every state at prefix 65 with the historical failure flag. Every bad compatible tape produces one of these paths.
* Lower certificate: at prefix 66 accept only flagged states whose full retained depth-64 diagonal **equals** the true integer diagonal. Every such path can be continued with the untouched actual suffix, preserving every supplied later color; an endpoint need not rejoin the true prime track.

Enumerate the histories up to the last allowed cut, preserving q_n, only on paths reaching the chosen acceptance set. Record the mask of **composite** reconstructed endpoints. A bank rules out the mask iff it hits it. At cut 22 the two sets contain exactly the same 656 masks. At cut 30 they again coincide, with 2,343 distinct masks. Exhaustive hitting-set search in increasing cardinality gives the table above. In an independent forward filtering replay using exact q_n, all three checks rejected every failure at prefix 65, and each of the three two-check subbanks retained failures. The backward splice search establishes the stronger statement over *all* alternative banks in the named menu.

This shares an information distinction with Wolfram rules: a finite boundary readout preserves one observable, not the full integer state. Past the verified binary reset, parity transports exactly by staggered Rule 90. There is no analogous reset shown here for the actual single-impulse Rule 30 source. [Primary Gilbreath background](https://people.maths.ox.ac.uk/~chase/gilbreath.pdf) · [Official statement of the Rule 30 prizes](https://rule30prize.org/).

## Standalone verifier for the early-wall optimum and splice obstruction

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function shapes(end,splice,m){
 const symbol=String.fromCharCode(40);
 const key=(f,b)=>String.fromCharCode(...f)+(b?symbol:"");
 const live=[new Map([[key([],false),{d:[],b:false}]])], edge=[null];
 let a=[];
 for(let n=1;n<=end;n++){
  a=step(a,actual[n-1]);const dest=new Map(), to=new Map();
  for(const [k,{d,b}] of live[n-1]) {
   const g=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((x,j)=>j>0&&n!==j+1&&(x-a[j])%8))continue;
    const c=b||(n<=D+1&&f.at(-1)>1),l=key(f,c);
    if(!dest.has(l))dest.set(l,{d:f,b:c});g.push([u,l]);
   }
   if(g.length)to.set(k,g);
  }
  edge.push(to);live.push(dest);
 }
 let good=new Set([...live[end]].filter(([k,{d,b}])=>b&&(!splice||d.every((u,j)=>u===a[j]))).map(([k])=>k));
 const support=[];support[end]=good;
 for(let n=end;n>0;n--){
  const prev=new Set();
  for(const [k,links] of edge[n]) if(links.some(([,l])=>good.has(l))) prev.add(k);
  good=prev;support[n-1]=good;
 }
 return {good:support[m],edge,support};
}
function masks(end,splice,m){
 const {good,edge,support}=shapes(end,splice,m), paths=new Map();
 const isPrime=(p)=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2};
 function walk(n,k,p,v,w){
  if(n===m){if(good.has(k)&&!paths.has(v))paths.set(v,w);return;}
  for(const [u,l] of edge[n+1].get(k)||[]){
    if(!support[n+1].has(l))continue;
    const z=p+2*u;
    walk(n+1,l,z,v|(isPrime(z)?0:1<<n),w.concat(u));
  }
 }
 walk(0,"",3,0,[]);return [...paths.keys()].sort((a,b)=>a-b);
}
function opt(m,ms){const h=[];for(let r=0;r<=4;r++){function visit(i,a,s){if(a.length===r){if(ms.every(t=>t&s))h.push(a);return;}for(let j=i;j<=m-(r-a.length)+1;j++)visit(j+1,a.concat(j),s|1<<(j-1));}visit(1,[],0);if(h.length)return [r,h.length,h.slice(0,12)];}}
function check(m, num, count, best, bank){
 const u=masks(65,false,m), l=masks(66,true,m);
 if(u.length!==num||u.join()!==l.join())throw Error("mask census mismatch");
 const result=opt(m,u);
 if(result[0]!==best||result[1]!==count||(bank&&result[2].join()!==bank.join()))throw Error("cover census mismatch");
 return {m,signatures:num,minimum:result[0],optimalBanks:result[1],firstBanks:result[2]};
}
console.log(check(9,200,2,4));
console.log(check(21,656,238,4));
console.log(check(22,656,1,3,[10,19,22]));
console.log(check(30,2343,1,3,[10,19,22]));
```

## Pricing the three sites as separate prime predicates

The wheel through 23 is sufficient at the same unique bank. The wheel through 19 is not: a bad tape with a zero rejection mask splices back to the actual diagonal. Over the three sites fixed to {10,19,22}, exactly **18** individual predicates are necessary and sufficient using primes through 23, with four optimal choices. That is not a globally optimal predicate bank when more than three sites are allowed. There are 167 attainable bad predicate masks through 23 and 156 through 19, identical for both acceptance sets. The 18-minimum is computed by hitting the 18 inclusion-minimal masks; for each unhit mask, branch on which of its bits to add. Paste this extension after the verifier above.

```js
function indiv(end,splice,ps){
 const m=22, sites=[10,19,22],{edge,support}=shapes(end,splice,m),ms=new Set();
 function go(n,k,p,w){
  if(n===m){ms.add(w);return;}
  for(const [u,l] of edge[n+1].get(k)||[]){
   if(!support[n+1].has(l))continue;
   const z=p+2*u, i=sites.indexOf(n+1);let c=w;
   if(i>=0)ps.forEach((q,j)=>{if(z!==q&&z%q===0)c|=1<<(i*ps.length+j)});
   go(n+1,l,z,c);
  }
 }
 go(0,"",3,0);return [...ms];
}
function solve(ms){
 ms=ms.sort((a,b)=>bits(a).length-bits(b).length);
 ms=ms.filter((a,i)=>!ms.slice(0,i).some(b=>(a&b)===b));
 if(ms[0]===0)return [false];
 let best=33, res=new Set(), seen=new Set();
 function rec(s,n) {
  if(n>best||seen.has(s))return;seen.add(s);
  const w=ms.find(t=>!(s&t));
  if(w===undefined){if(n<best)res.clear(),best=n;res.add(s);return;}
  for(const b of bits(w))rec(s|b,n+1);
 }
 rec(0,0);return [best,res.size,[...res].slice(0,20),ms.length];
}
function bits(w){let a=[];while(w){let l=w&-w;a.push(l);w^=l;}return a;}
const result=[];for(const ps of [[3,5,7,11,13,17,19],[3,5,7,11,13,17,19,23]]){const u=indiv(65,false,ps),l=indiv(66,true,ps);result.push({ps,nu:u.length,nl:l.length,upper:solve(u),lower:solve(l)});}
console.log(result);
```
