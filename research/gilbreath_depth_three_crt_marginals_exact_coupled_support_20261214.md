# Full local apex supports need not glue across odd primes

The [odd-prime-power valuation-layer calculation](./weil_gilbreath_odd_prime_power_valuation_layer_apex_support_20261214.md) shows that one frozen inner strip can retain all layers of a single prime, but two different primes can demand incompatible signs on a comparison. Here the incompatibility persists after allowing *every* physical comparison chamber, not just one frozen inner strip. It can be maximal at the first possible depth.

Let \((a,b,c)\) denote the three signed successive differences of four top entries, and work modulo an odd \(m\). Over positive lifts of any fixed top residue data, the exact support of the depth-three apex is
\[
 (\{\pm a\}+\{\pm c\})+\{0,\pm2b\}\pmod m.
\]
Indeed, in the symbolic unrolling the coefficient of each endpoint is a unit sign, and the middle is the sum of two signs, hence \(0,\pm2\). To check independence, write the final signed expression as \(\epsilon_0(b_1-a_1)+\epsilon_1(c_1-b_1)\), where \(a_1,b_1,c_1\) are independently signed versions of \(a,b,c\), and \(\epsilon_0,\epsilon_1\) may be chosen independently. The middle coefficient is then \(\epsilon_0-\epsilon_1\) times its first sign, and the endpoint signs are restored independently using their first signs. Every such expression is realized by some positive lifts by the strict-chamber realization for arbitrary residues used in the cited theorem. The case of half-gaps of odd prime *labels* is unchanged: any positive integral lift of the four half-gaps corresponds to positive increasing odd integer lifts of the five original labels, though not necessarily prime ones.

## A maximally coupled actual seed window

Take consecutive primes \(5,7,11,13,17\), half-gaps \((1,2,1,2)\), and hence \((a,b,c)=(1,-1,1)\). The support over odd-label lifts of those residues modulo 15 is exactly
\[
 \{0,\pm2,\pm4\}=\{0,2,4,11,13\}.
\]
It projects onto every residue mod 3 and mod 5. Yet it contains only five of the fifteen CRT pairs, the **smallest** support possible with those two full marginals. The mod-5 coordinate determines the mod-3 coordinate uniquely, even though neither is constant. The square test also sees full square marginals: jointly only \(0,1,4\bmod15\) occur, rather than all six CRT pairs of local squares. The actual prime window selects apex 0. This is an example of maximal coupling for a real input seed, not a distribution of lifted prime windows.

More generally, \((a,b,c)=(u,\pm u,u)\) with \(u\) a unit modulo 15 gives the same five-point progression up to multiplication by \(u\). Earlier depths cannot show a pair of full marginals at 3 and 5 because their support has at most four points. Increasing depth changes the situation: the claim here is sharp at depth three, not a persistent obstruction at arbitrary depth.

## Exact joint census at this depth

The formula has at most twelve values before reducing. Among the \(15^3\) residue triples, all the sizes from five through twelve occur with full marginals, and no others do. In that order the labeled counts are
\[
 (64,128,128,256,288,352,352,192).
\]
The first-prime replay below additionally gives actual consecutive-prime seeds for *every* possible size. The seeds beginning at \(5,17,67,19,397,113,313,277\) realize those sizes respectively. Sieve computations merely identify seeds; support over lifts follows from the exact formula.

The atlas's prime-budget ladder warns that telling which places work is not telling how they glue. The marked-span transfer illustrates retaining the joint lift fiber instead of the marginals. The 64-chamber cut profile is a nearby warning that a full address space need not retain its original adjacency. Here the obstruction is explicit at the level of residue reachability, not a bound on distances between real prime witnesses or the orange wall.

~~~js
function runs(){const p=[];const b=new Uint8Array(60000);for(let i=2;i*i<b.length;i++)if(!b[i])for(let k=i*i;k<b.length;k+=i)b[k]=1;for(let i=3;i<b.length;i+=2)if(!b[i])p.push(i);const m=(a,n)=>((a%n)+n)%n;
const S=(a,b,c,n)=>[...new Set([a,-a].flatMap(x=>[c,-c].flatMap(y=>[0,2*b,-2*b].map(z=>m(x+y+z,n)))))].sort((a,b)=>a-b);
const stats={}, first={};for(let i=0;i+4<p.length;i++){const w=p.slice(i,i+5);const d=w.slice(2).map((v,j)=>(v-2*w[j+1]+w[j])/2);let s=S(...d,15), s3=new Set(s.map(x=>x%3)).size,s5=new Set(s.map(x=>x%5)).size;if(s3===3&&s5===5){const apex=a=>a.length===1?a[0]:apex(a.slice(1).map((x,i)=>Math.abs(x-a[i])));stats[s.length]=(stats[s.length]??0)+1;if(!first[s.length])first[s.length]={w,d,s,apex:apex(w.slice(1).map((x,i)=>(x-w[i])/2))};}}
const all={}, witness={};for(let a=0;a<15;a++)for(let b=0;b<15;b++)for(let c=0;c<15;c++){let s=S(a,b,c,15);if(new Set(s.map(x=>x%3)).size===3&&new Set(s.map(x=>x%5)).size===5){all[s.length]=(all[s.length]??0)+1;if(!witness[s.length])witness[s.length]=[a,b,c];}}
return {stats,first,all,witness};}
console.log(runs());
~~~
