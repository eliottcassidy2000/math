# Completing the exceptional first blocker 5

**Proved.** Let \(q\ge11\) be prime, \(q\equiv1\bmod3\), cap the half-gaps at \(q+5\), and suppose the first odd prime not dividing \(q+8\) is 5. The longest all-wheel admissible raw word in the five-unit model has length **15** over these \(q\). Up to reversal, any word attaining 15 is
\[
(q+1,q+2,1,2,q+3,q+4,3,4,q+5,q+4,3,4,q+5,q+4,3).
\]
It is all-wheel admissible exactly for the following legal primes:
\[
q\equiv3\bmod5,\qquad q\bmod7\in\{2,4,6\},\qquad q\not\equiv9\bmod11.
\]
There is no extra restriction at 13, including when \(q=13\). The actual consecutive-prime run has at most **13** positive second-row multiples of \(q\). For \(q=13\), Dickson's prime tuple conjecture would give infinitely many exact realizations of that length.

## Scope and proof

This is the edge case omitted from the [compulsory mod-5 collar formula](https://github.com/eliottcassidy2000/math/blob/ef572e465915894a46f390c176896697ebf66ea6/research/erdos-gilbreath-five-unit-mod-five-collar-and-full-admissibility.md) for first blocker \(p\ge7\). In the \(p=5\) case the mod-5 wheel is not a frozen collar test. Use the same named mod-3 state graph as the [exact marked collar result](https://github.com/eliottcassidy2000/math/blob/08216dbabab5b93a761f47f9821209ad9bc5221d/research/shannon-gilbreath-five-unit-exact-marked-collar-two-wheel-bound.md), which already proves the raw upper bound \(B(5)=15\). The later [outside-endpoint argument](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) rules out attaching an off-shore endpoint to a recurrent path and bounds the full acyclic path by eight, so there is no hidden 15th label outside this board. Its only cycles occur at \(r=1\), and an acyclic word has length at most six. Run the \(r=1\) board with the actual shared phase mod 5 at each legal \(q\equiv1,3,4\bmod5\). The 15-step paths give precisely the indicated word and its reverse, both at \(q\equiv3\bmod5\). Missing classes can be normalized independently to zero for the wheel tests; this does not disturb the named transitions or test a different word.

The 16 marked offsets are the partial sums of twice that word. Enumerating their residue counts mod 7 and 11 gives the two filters; checking every residue modulo 13 gives no obstruction. All primes \(\ge17\) are automatic by cardinality and parity handles 2. For \(q=13\) the actual integer offsets are
\[
0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304.
\]
The respective numbers of filled classes at \(2,3,5,7,11,13\) are \(1,2,4,6,9,10\).

Among all primes the qualifying size parameters have relative natural density \(9/160\), i.e. \(3/20\) of the legal first-blocker-5 prime parameters. There are \(1\cdot1\cdot3\cdot9=27\) allowed invertible classes modulo \(3\cdot5\cdot7\cdot11\), out of 480, versus \(3/8\) legal first-blocker-5 parameters. The density follows from the prime number theorem in fixed arithmetic progressions. It is a density in \(q\), not a frequency of consecutive-prime runs.

For actual odd-prime blocks starting above 5, the first two wheels give the raw cap 15 and hence the output cap 13. No early-start correction is needed here: the initial three half-gaps from 3 are \(1,1,2\), and from 5 are \(1,2,1\). Their second differences are respectively 1 and 0, neither a positive multiple of \(q\ge11\). (The odd-prime half-gap table starts at 3.)

For the conditional sharpness at \(q=13\), assign each *unlisted* integer offset in \([0,304]\) a distinct auxiliary prime larger than 304, and fix the start by CRT so each unlisted offset is divisible by its assigned prime. No assigned prime divides a listed offset on this progression since their differences have absolute value \(\le304\). The 16 listed linear forms in the progression parameter remain admissible: at the auxiliary primes their constant residues are all nonzero; elsewhere the common progression slope is a unit and the original admissibility survives. Dickson therefore gives infinitely many simultaneous prime values of the listed forms, with all unlisted values composite once the start is large enough. This is conditional, not an observed prime block.

The named residue gate at 7 is the same kind of first-hit obstruction as the [earlier cap-14 next-wheel collar](https://github.com/eliottcassidy2000/math/commit/b6a9d9d827a3495865da35e34a2278caf96055ce), rather than a change to the recurrent cycle. In particular the ordinary mandatory-5 shortcut must not be used when 5 is itself the rotating blocker.

## Replay

Use the `mod`, `board`, `V`, and `E` declarations from the linked marked-collar replay. The label 14 through 18 stands for \(q+1\) through \(q+5\).

```js
function paths(p,q0,L){
 const a=V.map(([a])=>mod(a>5?a-13+q0:a,p)),P=new Set();
 function go(i,z,W){if(z===0||mod(z-a[i],p)===0)return;const U=W.concat(V[i][0]);if(U.length===L){P.add(U.join(','));return}for(const j of E[i])go(j,mod(z+a[j],p),U);}
 for(let i=0;i<V.length;i++)for(let z=1;z<p;z++)go(i,z,[]);
 return [...P].map(w=>w.split(',').map(Number));
}
function sizes(W,q){let s=0;return [0,...W.map(a=>s+=a>5?a-13+q:a)];}
let result=[];
for(const q5 of [1,3,4])for(const W of paths(5,q5,15)){
 let wheels=[7,11,13].map(p=>Array.from({length:p-1},(_,i)=>i+1).filter(q=>new Set(sizes(W,q).map(a=>mod(a,p))).size<p));
 result.push({q5,W,wheels,atMinus8:[7,11,13].map(p=>new Set(sizes(W,p-8).map(a=>mod(a,p))).size)});
}
if(result.length!==2||result.some(x=>x.q5!==3||String(x.wheels[0])!=='2,4,6'||String(x.wheels[1])!=='1,2,3,4,5,6,7,8,10'||x.wheels[2].length!==12))throw Error('classification');
const W=result[1].W,O=sizes(W,13).map(v=>2*v);
for(let q0=0;q0<13;q0++)if(new Set(sizes(W,q0).map(a=>mod(a,13))).size===13)throw Error('wheel 13');
if(String(O)!=='0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304')throw Error('offsets');
if([2,3,5,7,11,13].some(p=>new Set(O.map(z=>mod(z,p))).size>=p))throw Error('admissibility');
console.log(result);
```
