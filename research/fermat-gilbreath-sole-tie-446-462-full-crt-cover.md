# Full CRT covers for both shortest sole-tie cubic tapes

The [independent frontier](https://github.com/eliottcassidy2000/math/blob/7696aa5b4d33585d719f0f1897be87fbc5b82c7d/research/gilbreath-width-eight-one-literal-tie-wheel-frontier.md) distinguishes the sole majority tie (span 446, three live minority reversals) from the sole minority tie (span 462, two live reversals). The [weaker span 96](https://github.com/eliottcassidy2000/math/blob/3e36b4c8272a1e2e97eef86e54ba1a04010835d3/research/fermat-gilbreath-one-minority-tie-sharp-span-96-versus-462.md) permits extra majority ties. The 462 result requires the tied site to remain a minority site.

Here are explicit full interior covers for the two shortest literal-tie templates, using primes up to 233 and 257, respectively. These are verified upper bounds on covering cap, not minimal caps. Residues are **half-offset** addresses: a pair (p,r) means prescribe start n≡−2r mod p. For odd n every even number in the interval is automatically composite once n>257. Every unmarked odd position n+2j is divisible by a chosen p, while every marked endpoint is coprime to the chosen product. This is the same local-to-global distinction as the [zero-tie full-cover construction](https://github.com/eliottcassidy2000/math/blob/6334b5dc0da6dc773412ef78be43d0182f9de8c6/research/gilbreath-three-sign-cubic-prime-wheel-full-cover.md), here on two shorter and literally different templates.

```js
const G = [[4,5,6,9,15,28,56,100],[1,2,4,8,15,28,60,113]];
const covers = [[[3,2],[5,1],[7,5],[11,8],[13,10],[17,11],[19,17],[23,18],[29,19],[31,27],[37,35],[41,25],[43,13],[47,22],[53,7],[59,37],[61,21],[67,65],[71,32],[73,44],[79,20],[83,11],[89,79],[97,78],[101,71],[103,62],[107,53],[109,48],[113,31],[127,12],[131,23],[137,132],[139,115],[149,108],[151,102],[157,94],[163,100],[167,84],[173,105],[179,78],[181,97],[191,90],[193,70],[197,73],[199,43],[211,37],[223,57],[227,34],[229,42],[233,3]],[[3,2],[5,4],[7,4],[11,5],[13,5],[17,4],[19,14],[23,17],[29,8],[31,12],[37,8],[41,10],[43,5],[47,14],[53,36],[59,45],[61,34],[67,62],[71,68],[73,70],[79,47],[83,2],[89,12],[97,86],[101,74],[103,77],[107,64],[109,54],[113,49],[127,23],[131,10],[137,23],[139,6],[149,111],[151,121],[157,127],[163,120],[167,138],[173,87],[179,117],[181,103],[191,78],[193,100],[197,112],[199,85],[211,97],[223,42],[227,75],[229,73],[233,76],[239,28],[241,22],[251,6],[257,13]]];
function verify(g,L){
 const E=[0];for(const x of g)E.push(E.at(-1)+x);
 if(new Set(L.map(([p])=>p)).size!==L.length)throw Error("duplicate");
 let n=1n,W=2n;
 for(const [p,r] of L){
   for(let q=2;q*q<=p;q++)if(p%q===0)throw Error("nonprime");
   if(E.some(e=>e%p===r))throw Error("covered endpoint");
   const P=BigInt(p);
   while((n+2n*BigInt(r))%P)n+=W;
   W*=P;
 }
 for(let j=0;j<E.at(-1);j++)
   if(!E.includes(j)&&!L.some(([p,r])=>j%p===r))throw Error("uncovered");
 return {span:2*E.at(-1),cap:Math.max(...L.map(([p])=>p)),n:String(n),W:String(W)};
}
console.log(G.map((g,i)=>verify(g,covers[i])));
```

For each progression, the nine linear forms Wk+n+2e are admissible: a prime dividing W is avoided by construction; a prime outside W is greater than 7 and nine labels cannot exhaust its classes. Thus the prime-tuples conjecture would give infinitely many *consecutive* prime occurrences of each shortest literal-tie pattern. No such occurrence follows unconditionally; the independently verified endpoint census is compatible with these covers.
