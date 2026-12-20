# Exact one-erasure guard budgets for all 47 long cap-seven words

The [saturated-head result](https://github.com/eliottcassidy2000/math/blob/24c86b37f62d576d0e1ee37c5a5c4982bbac8b1c/research/erdos-gilbreath-cap-seven-all-47-robust-guard-linear-regimes.md) leaves open the exact one-erasure budgets for 44 shapes. Optimizing capped credit rather than requiring saturation gives both exact optima for all 47. For **both** count and cutoff, the loss from the independent-capacity bound is the same per word. The losses 0,1,2,3 occur on **3, 16, 13, 15** words, respectively. Equality of the two losses here is a census result, not assumed in the optimization. The record nine-run shape needs 31 primes and cutoff 131, confirming the prior three-shape result. These are freely chosen CRT guards, not the divisors of a specified actual run.

## Optimization and certificate

Write h for the number of omitted even positions and D for the span. Primes above D/2 can each guard exactly one prescribed hole without hitting any other even offset, including marks. Select optionally one permissible residue at each odd prime p≤D/2. If hole x has head load l_x, let S=Σ_x min(2,l_x) and let M be the number of head rows used. There are precisely 2h−S remaining incidences; each can be assigned to a fresh odd prime above D/2. Therefore:
- The cutoff takes the (2h−max S)-th prime above D/2. The optimum listed is larger than D/2 in every row, so a solution entirely in the head is not overlooked.
- The minimum number of primes is 2h−max(S−M). A capacity-one head row never helps this objective: delete it and assign its credit, if any, to a tail prime at the same cost.

The replay solves each objective independently with fee ε=0 or 1. A row's marginal gain equals the number of its holes still below load two, less ε. This cannot increase when other rows are assigned. Thus rows of nonpositive marginal gain may be dropped even at an intermediate search node; the sum of the best remaining nonnegative gains is a valid upper bound. Enumerating every residue option that can still beat the incumbent, along with omission, certifies optimality. For the baseline value use the sum of individual head capacities minus applicable fees, with zero-credit rows omitted.

| Word | Common loss | Least cutoff | Least bank size |
|---|---:|---:|---:|
| 37651545154 | 1 | 107 | 27 |
| 37651545156 | 1 | 109 | 28 |
| 76515451545 | 2 | 113 | 29 |
| 76515451567 | 0 | 127 | 30 |
| 65154515451 | 1 | 101 | 25 |
| 65154515673 | 1 | 109 | 28 |
| 51545154515 | 1 | 97 | 24 |
| 15451545156 | 1 | 101 | 25 |
| 54515451567 | 2 | 113 | 29 |
| 45154515673 | 1 | 107 | 27 |
| 15123732373 | 0 | 79 | 21 |
| 72427242724 | 3 | 103 | 26 |
| 24272427242 | 3 | 101 | 25 |
| 24272427246 | 3 | 103 | 26 |
| 42724272427 | 3 | 103 | 26 |
| 37323732151 | 0 | 79 | 21 |
| 64272427242 | 3 | 103 | 26 |
| 64272427246 | 2 | 109 | 28 |
| 376515451545 | 1 | 113 | 29 |
| 376515451567 | 1 | 131 | 31 |
| 765154515451 | 2 | 113 | 29 |
| 765154515673 | 1 | 131 | 31 |
| 651545154515 | 2 | 103 | 26 |
| 515451545156 | 2 | 103 | 26 |
| 154515451567 | 2 | 113 | 29 |
| 545154515673 | 1 | 113 | 29 |
| 724272427242 | 3 | 103 | 26 |
| 724272427246 | 3 | 109 | 28 |
| 242724272427 | 3 | 103 | 26 |
| 642724272427 | 3 | 109 | 28 |
| 3765154515451 | 1 | 113 | 29 |
| 3765154515673 | 1 | 139 | 33 |
| 7651545154515 | 2 | 127 | 30 |
| 6515451545156 | 2 | 113 | 29 |
| 5154515451567 | 2 | 127 | 30 |
| 1545154515673 | 1 | 113 | 29 |
| 7242724272427 | 2 | 113 | 29 |
| 37651545154515 | 1 | 127 | 30 |
| 76515451545156 | 3 | 137 | 32 |
| 65154515451567 | 3 | 137 | 32 |
| 51545154515673 | 1 | 127 | 30 |
| 376515451545156 | 3 | 139 | 33 |
| 765154515451567 | 3 | 151 | 35 |
| 651545154515673 | 3 | 139 | 33 |
| 3765154515451567 | 2 | 151 | 35 |
| 7651545154515673 | 2 | 151 | 35 |
| 37651545154515673 | 3 | 163 | 37 |

## Standalone exact replay

```js
function solve(w,fee){
 const z=[0];for(const c of w)z.push(z.at(-1)+2*(+c));
 const span=z.at(-1),h=Array.from({length:span/2-1},(_,i)=>2*i+2).filter(x=>!z.includes(x));
 const isP=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
 const rows=[];
 for(let p=3;p<=span/2;p+=2)if(isP(p)){
   const o=[]; for(let a=0;a<p;a++)if(z.every(x=>(a+x)%p)){
     const s=h.flatMap((x,i)=>(a+x)%p===0?[i]:[]);
     if(s.length)o.push(s);
   }
   const c=Math.max(...o.map(s=>s.length));
   if(c>fee)rows.push({p,c,o});
 }
 const A=rows.reduce((s,r)=>s+r.c-fee,0),L=new Uint8Array(h.length);
 let nodes=0,best=-Infinity;
 function visit(todo,T){
   nodes++;if(!todo){if(T>best)best=T;return;}
   let ub=T,chosen=-1,next=null;
   for(let i=0;i<rows.length;i++)if(todo>>i&1){
     const R=rows[i], opts=R.o.map(s=>[s,s.reduce((n,x)=>n+(L[x]<2),0)-fee]).filter(([,d])=>d>0);
     const b=Math.max(0,...opts.map(([,d])=>d));ub+=b;
     if(!b){visit(todo^(1<<i),T);return;}
     if(chosen<0||opts.length<next.length){chosen=i;next=opts;}
   }
   if(ub<=best)return;
   next.sort((a,b)=>b[1]-a[1]);const rest=todo^(1<<chosen);
   for(const [s,d] of next){for(const x of s)L[x]++;visit(rest,T+d);for(const x of s)L[x]--;if(ub<=best)return;}
   visit(rest,T);
 }
 visit((1<<rows.length)-1,0);
 const p=[];for(let t=Math.floor(span/2)+1;p.length<2*h.length-best;t++)if(isP(t))p.push(t);
 return {w,fee,defect:A-best,opt:fee?2*h.length-best:p.at(-1),nodes};
}
const W=["37651545154","37651545156","76515451545","76515451567","65154515451","65154515673","51545154515","15451545156","54515451567","45154515673","15123732373","72427242724","24272427242","24272427246","42724272427","37323732151","64272427242","64272427246","376515451545","376515451567","765154515451","765154515673","651545154515","515451545156","154515451567","545154515673","724272427242","724272427246","242724272427","642724272427","3765154515451","3765154515673","7651545154515","6515451545156","5154515451567","1545154515673","7242724272427","37651545154515","76515451545156","65154515451567","51545154515673","376515451545156","765154515451567","651545154515673","3765154515451567","7651545154515673","37651545154515673"];
for(const w of W){
 const a=solve(w,0), b=solve(w,1);
 if(a.defect!==b.defect) throw Error("loss mismatch "+w);
 console.log(w,a.defect,a.opt,b.opt);
}
```
