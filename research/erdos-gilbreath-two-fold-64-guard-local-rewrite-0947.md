# Same-period rewrites lower the guarded wheel exponent to 0.9471368

Starting from [Hadamard's 64-switch certificate](https://github.com/eliottcassidy2000/math/blob/401f8a6a07a52cc83f77cb8ad59c683b60165be2/research/hadamard-gilbreath-two-fold-64-guard-wheel-below-one.md), local rewrites reduce the **full-union** wheel exponent from 0.960085101259… to **0.947136812349…**. The period is still 10,496 and the number of independent bits is still 64. This is an exact certified candidate, not a global optimum.

A rewrite replaces two adjacent rows while holding the incoming guard, the outgoing guard and the total width fixed. For row `[g,m,d,s]` the width is `g+2m+2s`; the two rows may change their common guard. Both must satisfy `s>d>0` and `|g-m|=|h-m|=|m-s|=2d` with their own next guard h. Thus every original switch still has the same second fold under either sign. The replacement preserves the start and end positions of the pair and leaves all later rows fixed. Because the period is fixed, the same 5,120 unit classes can score the before and after configurations. Sampled classes helped choose the edits, but the certificate checks all classes.

The exact wheel comparison is Hadamard's reciprocal-gap formula, with the coverage interpretation made exact at large repeat counts by [Euler's cutoff lemma](https://github.com/eliottcassidy2000/math/blob/9b8b95bf269a6077094071a10539a917715a7e3d/research/euler-gilbreath-period-wheel-exact-prime-cutoffs.md). The integer sum below bounds the exponent between 310357790670737496334/327680000000000000000 and 310357790670737501454/327680000000000000000.

~~~js
const rows=[[53,37,8,21],[21,15,3,21],[9,29,10,49],[49,31,9,49],[13,33,10,53],[53,43,5,33],[33,17,8,33],[1,17,8,33],[33,23,5,33],[13,15,1,17],[17,21,2,25],[25,31,3,25],[37,43,3,49],[49,45,2,49],[41,31,5,21],[21,37,8,21],[53,33,10,13],[13,23,5,13],[33,35,1,37],[33,39,3,33],[45,23,11,45],[1,27,13,53],[53,27,13,53],[1,25,12,49],[49,35,7,49],[21,17,2,13],[13,33,10,53],[53,55,1,53],[53,45,4,53],[37,31,3,37],[25,37,6,49],[49,39,5,49],[29,39,5,49],[49,27,11,49],[5,13,4,5],[21,37,8,21],[53,47,3,53],[41,33,4,25],[25,35,5,25],[45,47,1,45],[49,29,10,49],[9,29,10,49],[49,35,7,21],[21,23,1,25],[21,37,8,53],[53,55,1,53],[53,47,3,41],[41,27,7,13],[13,23,5,33],[33,35,1,33],[33,17,8,33],[1,15,7,29],[29,15,7,29],[1,3,1,5],[5,27,11,49],[49,25,12,49],[1,21,10,41],[41,27,7,41],[13,11,1,13],[9,17,4,25],[25,35,5,45],[45,43,1,41],[41,43,1,45],[45,49,2,45]];
const edits=[[12,[25,37,6,49]],[13,[49,7,21,49]],[16,[21,17,2,21]],[17,[13,49,18,85]],[18,[13,1,6,13]],[19,[13,23,5,33]],[28,[53,71,9,53]],[29,[53,25,14,53]],[30,[53,39,7,25]],[35,[5,9,2,5]],[36,[5,23,9,41]],[37,[41,47,3,53]],[38,[53,39,7,25]],[41,[49,45,2,41]],[42,[49,33,8,17]],[58,[41,3,19,41]],[59,[41,25,8,9]],[63,[41,43,1,41]],[64,[41,47,3,53]]];
for(const [i,a] of edits)rows[i-1]=a;
function proof(rows){
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
let p=0,a=[];
for(let i=0;i<rows.length;i++){
 const [g,m,d,s]=rows[i],h=rows[(i+1)%rows.length][0];
 if(!(g>0&&m>0&&s>d&&d>0&&Math.abs(g-m)===2*d&&Math.abs(h-m)===2*d&&Math.abs(m-s)===2*d))throw Error("guard");
 a.push(...[0,g,g+m,g+m+s-d,g+m+s+d,g+m+2*s].map(x=>p+x));
 p+=g+2*m+2*s;
}
if(p!==10496||new Set(a).size!==384)throw Error("period");
let lo=0n,N=0; const scale=10n**15n;
for(let u=1;u<p;u++)if(gcd(u,p)===1){
 const x=a.map(t=>t*u%p).sort((a,b)=>a-b);
 let g=p+x[0]-x.at(-1);
 for(let j=1;j<x.length;j++)g=Math.max(g,x[j]-x[j-1]);
 lo+=BigInt(p)*scale/BigInt(g); N++;
}
return {p,N,lo,den:scale*BigInt(N*rows.length)};
}
const {lo,N,den}=proof(rows);
if(N!==5120||lo!==310357790670737496334n||den!==327680000000000000000n)throw Error("wheel");
if(1000n*(lo+BigInt(N))>=948n*den)throw Error("exponent");
~~~

Full-union admissibility bounds the dilation needed to pass every prime wheel. Obtaining actual consecutive-prime windows for all masks still requires the prime k-tuple conjecture; no claim is made about the leading Gilbreath wall.
