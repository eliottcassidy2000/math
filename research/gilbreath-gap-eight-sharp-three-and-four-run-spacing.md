# Sharp spacing of three and four cap-eight extremal runs

Use [Euler's six 41-prime templates and sharp pair distance](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md), and extend the [cap-ten triangle sieve](https://github.com/eliottcassidy2000/math/blob/32471689ed76646b647b6884dc6b02e6306563ff/research/gilbreath-gap-ten-extremal-run-pair-and-triple-separation.md). Each individual run is a maximal-length block of consecutive primes with every full gap at most eight.

| Number of runs | Minimum span of their starts permitted by every wheel | One exact normalized start list |
|---|---:|---|
| Three | 163,542,359,400 | 0, 130,673,713,170, 163,542,359,400 |
| Four | 1,019,146,938,810 | 0, 32,868,646,230, 163,542,359,400, 1,019,146,938,810 |

The labels in the upstream order (indexed from zero) are respectively (0,2,3) and (2,3,5,0). The minima are **unconditional lower bounds for actual start spacings** and exact for wheel admissibility; attaining either with primes is conditional on Dickson and a composite guard for the individually disjoint rails.

Every pair distance is in one of 36 arithmetic lists modulo the common period 23#. Process those lists by increasing span, retaining a pair only if its union passes all primes through 82. Fix the exterior first and last labels of a candidate. A possible middle start must be joined to both via retained pair distances, all shorter than the exterior span. For triples, retain it only when its union with the endpoints passes through 123. For quadruples, compare two such middles, test their mutual pair and then test the complete union through 164. A union with at most 164 offsets cannot cover a larger prime. This is a complete search, not an independence assumption or a claim that pair tests imply the four-way test. The bound on the first individual start from the upstream 23# address makes all tested primes smaller than the first site of any actual extremizer, so filling a residue is an unconditional veto.

Replay using the upstream six lists as V. The pair sieve within each priority cycle is processed in increasing residue order, implementing a merge of all 36 lists. The loop caps in the replay exceed the first accepted outer span in each case.

~~~js

const N=6,Q=223092870, X=[133257821,203708201,74549171,148543511,19384481,89834861];
const primes=Array.from({length:170},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>23;});
const f=primes.map(p=>(1n<<BigInt(p))-1n),M=V.map(v=>primes.map(p=>v.reduce((b,x)=>b|(1n<<BigInt(x%p)),0n)));
function rot(b,d,t){const p=BigInt(primes[t]),a=BigInt(d%primes[t]);return ((b<<a)|(b>>(p-a)))&f[t];}
function pass(i,j,D,h=-1,e=0){return primes.every((p,t)=>p>(h<0?82:123)||(M[i][t]|rot(M[j][t],D,t)|(h<0?0n:rot(M[h][t],e,t)))!==f[t]);}
const L=[];for(let i=0;i<N;i++)for(let j=0;j<N;j++)L.push([(X[j]-X[i]+Q)%Q||Q,i,j]);L.sort((a,b)=>a[0]-b[0]);

{
const edge=Array.from({length:N},()=>Array.from({length:N},()=>new Set()));
let pair=null,tri=null;
outer:for(let b=0;b<=50000;b++)for(const [d,i,j] of L){
 const D=d+b*Q;if(!pass(i,j,D))continue;
 pair??=[D,i,j];
 for(let h=0;h<N;h++)for(const e of edge[i][h]){if(e>=D)break;if(edge[h][j].has(D-e)&&pass(i,j,D,h,e)){tri=[D,e,i,h,j,b];break outer;}}
 edge[i][j].add(D);
}
if(JSON.stringify(tri)!=='[163542359400,130673713170,0,2,3,733]') throw Error('triple');

}
{

function clique(i,j,D,C){return primes.every((p,t)=>p>41*(2+C.length)||(M[i][t]|rot(M[j][t],D,t)|C.reduce((a,[h,e])=>a|rot(M[h][t],e,t),0n))!==f[t]);}
const E=Array.from({length:N},()=>Array.from({length:N},()=>new Set()));
let quad=null;
outer:for(let b=0;b<=40000;b++)for(const [d,i,j] of L){
 const D=d+b*Q;if(!pass(i,j,D))continue;
 const mids=[];
 for(let h=0;h<N;h++)for(const e of E[i][h]){if(e>=D)break;if(E[h][j].has(D-e)&&pass(i,j,D,h,e)){for(const [l,s] of mids){
    const t=s<e?E[l][h].has(e-s):E[h][l].has(s-e);
    if(t&&clique(i,j,D,[[h,e],[l,s]])){quad=[D,e,s,i,h,l,j,b];break outer;}
 }mids.push([h,e]);}}
 E[i][j].add(D);
}
if(JSON.stringify(quad)!=='[1019146938810,163542359400,32868646230,2,5,3,0,4568]') throw Error('quadruple');

}
~~~
