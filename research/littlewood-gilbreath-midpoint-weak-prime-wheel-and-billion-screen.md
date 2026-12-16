# Eight-source full-rank sign tapes: admissible minima and a billion-prime-range screen

The [single-sign classification](https://github.com/eliottcassidy2000/math/blob/b147535abec22462daf8a9d9764228c21a3bdedc/research/littlewood-gilbreath-single-negative-rank-placement-census.md) leaves just the two boundary gates at row 4 for eight sources. Orient the tape so the first row of comparisons is left minus right, positive (or nonnegative if ties are allowed). There is just one strict negative comparison, at the left or the right end when forming row 4. A tape can be reflected to treat the opposite overall orientation. At a tie we count the tape as compatible with the indicated frozen branch; this does not give a strict chamber.

All results in this table are in full gap units and require locally admissible endpoint offsets.

| Other comparisons | Exception in row 4 | Minimum span | Minimum peak gap |
|---|---|---:|---:|
| Strict | Left | 642 | 300 |
| Strict | Right | 654 | 300 |
| Ties allowed | Left | 220 | 60 |
| Ties allowed | Right | 216 | 92 |

The [strict span minima](https://github.com/eliottcassidy2000/abstract-structures/blob/a2891ca4163828f9bd1ceac473288c01a1e265d9/abstract-concepts/gilbreath-midpoint-sign-sharp-span-and-prime-admissibility.md) were already known. The other minima follow by exact enumeration of nonnegative boundary parameters. At the shortest weak left span, one half-gap word works, (54,26,10,6,5,4,3,2). At the shortest weak right span, exactly two work: (46,24,14,9,6,4,3,2) and (54,24,11,6,4,3,3,3). The shortest-peak weak left word is instead (30,21,16,15,15,15,15,15). In the strict chambers the two peak minimizers are (150,87,45,23,12,7,5,4) and (150,76,41,24,15,10,8,7), both different from the span minimizers.

## Real prime screen

A segmented prime sieve enumerated **50,847,525** eight-gap windows on the consecutive odd primes through 10^9. No window realizes the full sign pattern, even allowing ties. After orienting the first row in descending order and checking both placements, the counts of windows surviving each successive comparison row are:

| Pattern | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Strict, either placement independently | 1094 | 0 | 0 | 0 | 0 | 0 | 0 |
| Weak, left | 4204 | 241 | 100 | 8 | 1 | 0 | 0 |
| Weak, right | 4204 | 241 | 100 | 1 | 0 | 0 | 0 |

The deepest partial match has gaps (34,20,12,10,8,6,4,2) from prime 668374957 to 668375053. Its left exception is indeed present at row 4, and row 5 has signed differences (0,6,0). But row 6 has differences (−6,6): an unwanted second negative. I also checked the nine displayed consecutive primes by trial division on the full interval.

The peak bound pushes the strict exclusion further. The first prime gap large enough to permit a peak of at least 300 is the 320 record after 2300942549, by [Lander and Parkin's maximal-gap table](https://electronicsandbooks.com/edt/manual/Magazine/M/Mathematics%20of%20Computation/1960-2002/pdf/1967_v021_n099/2003253.pdf#page=6). That particular gap cannot work: its next two gaps are 40,80, and its two previous ones read backward are 28,32, so it cannot begin a monotone eight-gap word on either side. It cannot be internal because it exceeds every adjacent gap. This does not exclude later qualifying gaps.

## Replay: local minima

Let t_r be the rightmost half-gap array entry at row r. Backward signed suffix summation fixes all rows. For the left exception only x_(3,0) can fail its required sign or positivity: it equals t_3+2t_4−2t_6−t_7. Treat this entry as independent with the same nonnegativity or positivity rule, and solve for t_7. The row-4 negative must be strict, which here says not all of t_4,...,t_7 vanish. For the right exception only x_(3,3) can fail: it is t_3−t_4, so set t_3=t_4+e; row-4 strict negativity requires t_4≥1. These substitutions give nonnegative objective weights and finite complete enumeration. Only primes 2,3,5,7 matter for local admissibility of nine even-spaced offsets.

```js
const local=(strict,lim,pos)=>{
const make=t=>{let y=[t.at(-1)];for(let r=6;r>=0;r--){let x=Array(y.length+1);x[y.length]=t[r];for(let i=y.length-1;i>=0;i--)x[i]=x[i+1]+((r+1===4&&i===(pos?y.length-1:0))?-1:1)*y[i];y=x;}return y};
const mins=Array(8).fill(strict?1:0);mins[0]=1;
if(pos)mins[4]=1;
const cost=pos?[8,28,56,70,56,28,8,1]:[8,28,56,69,52,22,4,1];
let best=lim,sol=[],by=[];
function rec(j,u,a){if(j===8){const t=a.slice();if(pos)t[3]+=t[4];else{t[7]=t[3]+2*t[4]-2*t[6]-a[7];if(t[7]<(strict?1:0)||t.slice(4).every(x=>!x))return}
 const g=make(t);if(g.some(x=>x<1)||g.reduce((x,y)=>x+y,0)!==u)throw Error("bad bound");
 let w=g;for(let d=1;d<8;d++){const z=w.slice(0,-1).map((x,j)=>x-w[j+1]);if(z.some((x,j)=>(d===4&&j===(pos?z.length-1:0))?x>=0:strict?x<=0:x<0))throw Error("unrealized");w=z.map(Math.abs);}
 by[u]=(by[u]||0)+1;let E=[0];for(const x of g)E.push(E.at(-1)+2*x);if([3,5,7].every(p=>new Set(E.map(x=>x%p)).size<p)){if(u<best)sol=[];best=u;sol.push({g,E,t,a:a.slice()});}return;}
 const start=mins[j], rem=mins.slice(j+1).reduce((s,x,k)=>s+x*cost[j+k+1],0);
 for(let k=start;u+k*cost[j]+rem<=best;k++){a.push(k);rec(j+1,u+k*cost[j],a);a.pop()}}
rec(0,0,[]);return{strict,pos,best,sol,examined:by.slice(0,best+1).reduce((s,t)=>s+t,0),admissible:sol.length}
};
for(const strict of [false,true])for(const pos of [0,1]) {
 console.log(local(strict,strict?350:150,pos));
 const peak=eval("("+local.toString()
   .replace("pos?[8,28,56,70,56,28,8,1]:[8,28,56,69,52,22,4,1]",
            "pos?[1,7,21,35,30,21,7,1]:[1,7,21,34,31,15,3,1]")
   .replace("g.reduce((x,y)=>x+y,0)!==u","g[0]!==u")+")");
 console.log(peak(strict,strict?160:60,pos));
}
```

## Replay: consecutive-prime paths

```js
const run=MAX=>{
const B=1<<20,K=Math.floor(Math.sqrt(MAX)),f=new Uint8Array(K+1),P=[];
for(let p=2;p<=K;p++)if(!f[p]){if(p>2)P.push(p);for(let j=p*p;j<=K;j+=p)f[j]=1;}
const g=new Int32Array(16),w=new Int32Array(8);let pprev=0,pos=0,count=0,windows=0;const H=Array.from({length:4},()=>Array(8).fill(0)),F=Array.from({length:4},()=>[]),Best=Array(4).fill(null);
function test(k,head,sgn,p){
 for(let j=0;j<8;j++)w[j]=g[sgn===1?head+j:head+7-j];
 let depth=0;
 for(let d=1,l=7;d<=7;d++,l--){
  let ok=true;for(let i=0;i<l;i++){const z=w[i]-w[i+1];if(d===4&&i===((k&1)?l-1:0)){if(z>=0){ok=false;break}}else if(k<2?z<=0:z<0){ok=false;break}w[i]=Math.abs(z)}
  if(!ok)break;H[k][d]++;depth=d;
 }
 if(!Best[k]||depth>Best[k][0])Best[k]=[depth,p,sgn,...g.slice(head,head+8)];
 if(depth===7)F[k].push([p,sgn,...g.slice(head,head+8)]);
}
for(let lo=3;lo<=MAX;lo+=2*B){const hi=Math.min(MAX,lo+2*(B-1)),U=new Uint8Array(1+((hi-lo)>>1));
 for(const p of P){if(p*p>hi)break;let q=Math.max(p*p,Math.ceil(lo/p)*p);if(!(q&1))q+=p;for(let i=(q-lo)>>1;i<U.length;i+=p)U[i]=1;}
 for(let j=0;j<U.length;j++)if(!U[j]){const p=lo+2*j;count++;if(pprev){g[pos]=g[pos+8]=p-pprev;pos=(pos+1)&7;if(count>=9){windows++;
   if(g[pos]===g[pos+7]){pprev=p;continue;}const sgn=g[pos]>g[pos+7]?1:-1;
   let prev=g[sgn===1?pos:pos+7],sw=true,ss=true;
   for(let i=1;i<8;i++){let z=g[sgn===1?pos+i:pos+7-i];if(z>prev){sw=false;break}if(z===prev)ss=false;prev=z;}
   if(ss&&sw){test(0,pos,sgn,p);test(1,pos,sgn,p)}
   if(sw){test(2,pos,sgn,p);test(3,pos,sgn,p)}
 }}pprev=p;}
}
return{MAX,count,windows,H,F,Best}
};
console.log(run(1000000000));
```

This is an exact scan of the named range and an exact local wheel optimization, not a proof of nonoccurrence on all primes or a Gilbreath proof.
