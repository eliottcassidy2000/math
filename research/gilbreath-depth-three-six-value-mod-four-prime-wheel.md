# Depth three: the 3–5 wheel and mod 4 force periodic pieces

Let consecutive primes >5 have half-gaps in {B,B+1,B+2} and {B+H,B+H+1,B+H+2}, with B≥1 and H≥15. Consider a consecutive run of *third* absolute differences that are all >8 and equal modulo 4. Then all but at most 22 transition windows belong to at most two pieces in which the half-gaps repeat with period 4, 8, or 12. In particular, the actual prime run has length O(log(2+B+H)). No signed comparisons, corrected-row periods, or exact equality of heights are hypotheses.

This extends [the depth-two lemma](https://github.com/eliottcassidy2000/math/blob/7ac515ca876e163ef7af3f67ab46921f22f302f3/research/gilbreath-depth-two-six-value-prime-wheel-forces-four-period-blocks.md). The two sieve primes are individually insufficient for this simple-cycle argument. With prime wheel 15, mod 2 alone or mod 3 alone still allows recurrent branching, in 468 and 16 cyclic components respectively (counting the labelled phase graphs).

## Proof

Subtract B+1 from inputs, so each is δH+ε for δ∈{0,1}, |ε|≤1. After k absolute-difference operations (k≤3), every cell has an affine form αH+β for H≥9, with α∈{0,1} and |β|≤2^k. This is an induction: unequal parent slopes have a fixed sign since H exceeds the maximum perturbation, and equal slopes cancel exactly. Thus outputs from quadruples can be tagged once for all large H. Among slope-one third differences the exact β range is −6 through 2 (check the six-letter quadruple table, or add the replay test below); slope zero is at most 8. For H≥15, hot means exactly slope one, and a fixed mod-4 output is a fixed residue of β alone, after subtracting the constant H.

For each pair of gap phases B,H mod 15 and β mod 4, keep three latest letters and the first prime phase mod 15. An edge appends a fourth letter, checks the hot residue, adds twice the first half-gap to the first phase, and checks the five boundary primes against 3 and 5. Use an H representative ≥18 in each mod-15 class; the prior argument shows that both the hot test and β are independent of that representative. This gives 900 finite graphs. Of them 341 have cycles. Their cyclic SCCs are exactly 1920 size-four, 36 size-eight and 16 size-twelve components, all simple cycles. A path meets at most two of them and at most 21 other vertices. Excluding cycle-internal edges leaves at most 22 transitions, proving the periodic decomposition.

Inside a periodic piece, sample every period boundary. The primes there form an arithmetic progression with positive stride ≤24(B+H+2). For each prime q up to half the number of samples, q must divide the stride: otherwise at least two distinct primes in the progression are divisible by q. Their product as q ranges over those small primes divides the stride. The elementary primorial bound then gives the stated logarithmic length. This does not assume the sieve graph itself describes consecutive primes exactly; every actual run is a path, not conversely.

**Actual example.** The consecutive primes 225157, 225161, 225163, 225167, 225217, 225221, 225223, 225227 give half-gaps (2,1,2,25,2,1,2) with third differences (22,22,22,22). The bands can be B=1, H=22. The condition is still a narrow-band hypothesis, not a claim about all hot runs or the wall.

```js
const run=((H0=18,q=3,rq=3,d=3,w=2)=>{
const U=w+1,K=2*U,L=K**d,E=Array.from({length:L*q},()=>[]),mod=(x,p)=>(x%p+p)%p,gcd=(x,y)=>y?gcd(y,x%y):x,ok=Array.from({length:q},(_,i)=>gcd(i,q)===1);
function diff(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
const tuples=Array.from({length:L*K},(_,i)=>Array.from({length:d+1},(_,j)=>Math.floor(i/K**(d-j))%K));
let answers=[];
for(let b=0;b<q;b++)for(let h=0;h<q;h++){
 const H=H0+mod(h-H0,q), v=i=>i%U+Math.floor(i/U)*H;
 const steps=Array.from({length:K},(_,i)=>2*(b+v(i))%q);
 const bank=Array.from({length:rq},()=>[]);
 for(let i=0;i<tuples.length;i++){
  const t=tuples[i],y=diff(t.map(v));
  if(y<=w*2**(d-1))continue;
  bank[((y-H)%rq+rq)%rq].push([Math.floor(i/K)*q,(i%L)*q,t.map(x=>steps[x])]);
 }
 for(let y=0;y<rq;y++){
  for(const row of E)row.length=0;
  for(const [i,j,t] of bank[y])for(let r=0;r<q;r++)if(ok[r]){
   let z=r, good=true;
   for(const x of t){z=(z+x)%q;if(!ok[z]){good=false;break}}
   if(good)E[i+r].push(j+(r+t[0])%q);
  }
  const n=E.length, pre=new Int32Array(n).fill(-1),low=new Int32Array(n),id=new Int32Array(n).fill(-1),S=[],C=[];let cur=0;
  function dfs(v){low[v]=pre[v]=cur++;S.push(v);
   for(const u of E[v]){if(pre[u]<0){dfs(u);low[v]=Math.min(low[v],low[u]);} else if(id[u]<0)low[v]=Math.min(low[v],pre[u]);}
   if(low[v]===pre[v]){const c=[];for(;;){const u=S.pop();c.push(u);id[u]=C.length;if(u===v)break;}C.push(c);}
  }
  for(let i=0;i<n;i++)if(pre[i]<0)dfs(i);
  const cyclic=C.map(a=>+(a.length>1||E[a[0]].includes(a[0])));
  let cyc=[],branch=[];
  for(let i=0;i<C.length;i++)if(cyclic[i]){cyc.push(C[i].length);const B=C[i].filter(v=>E[v].filter(u=>id[u]===i).length>1);if(B.length)branch.push([C[i].length,B.length]);}
  const tC=new Int16Array(C.length),tA=new Int16Array(C.length);
  for(let i=0;i<C.length;i++){
   for(const v of C[i])for(const u of E[v])if(id[u]!==i){if(id[u]>=i)throw Error('SCC order');tC[i]=Math.max(tC[i],tC[id[u]]);tA[i]=Math.max(tA[i],tA[id[u]]);}
   tC[i]+=cyclic[i];tA[i]+=1-cyclic[i];
  }
  answers.push({b,h,y,cyc,branch,nC:Math.max(...tC),nA:Math.max(...tA)});
 }
}
return answers;
});
const stats=(q,t)=>{
 const a=run(18,q,t),lens={};
 for(const x of a)for(const n of x.cyc)lens[n]=(lens[n]||0)+1;
 return [a.filter(x=>x.cyc.length).length,lens,
         a.reduce((p,x)=>p+x.branch.length,0),
         Math.max(...a.map(x=>x.nC)),Math.max(...a.map(x=>x.nA))];
};
const a=stats(15,4);
if(JSON.stringify(a)!==JSON.stringify([341,{4:1920,8:36,12:16},0,2,21]))throw Error("mod 4");
if(stats(3,4)[2]!==4||stats(5,4)[2]!==20)throw Error("single-prime branch"); 
if(stats(15,2)[2]!==468||stats(15,3)[2]!==16)throw Error("coarser observations");
const beta=new Set();
for(let n=0;n<1296;n++){
 let w=[3,2,1,0].map(j=>Math.floor(n/6**j)%6)
                .map(i=>i%3+18*(i>=3));
 while(w.length>1)w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));
 if(w[0]>8)beta.add(w[0]-18);
}
if([...beta].sort((x,y)=>x-y).join()!=="-6,-5,-4,-3,-2,-1,0,1,2")throw Error("affine range");
```
