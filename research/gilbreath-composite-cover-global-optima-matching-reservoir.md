# All-prime composite-hole modulus via a matching tail

[Hadamard's ten finite-bank optima](https://github.com/eliottcassidy2000/math/blob/fe5c66bf3e926b213bfa0fcafd9e2a3b5cabc572/research/gilbreath-smallest-composite-cover-modulus-versus-prime-cutoff.md) measure the product of primes forced into a CRT certificate, not the least start or the primality of endpoints. Eight single-collar values are now exact over **all** primes. The two joined cases are not part of the numerical claim.

## Finite reservoir and residual matching

Let H be the outstanding holes and E the protected offsets after the fixed phases. Take D to be the largest nonzero distance from a hole to any hole or endpoint. If all positions have the same parity and the free primes are odd, take half that distance. Above D every prime strikes at most one hole and can strike any chosen hole without touching an endpoint. Only the first |H| free primes above D need ever be kept: assign each hole one covering prime and drop unused factors. Any tail prime outside the first |H| can be replaced by a cheaper unused one. This is a global finite cutoff, not a check of stability after adding a few primes.

For each prime, branch only on phases striking at least two currently outstanding holes, or leave the prime uncommitted for the residual matching. In the residual problem connect a prime to a hole exactly when its strike residue is legal. Scan unused primes in increasing order and accept a prime precisely when an augmenting path can match all accepted primes to distinct holes. Stop when all holes are matched. Matchable prime sets satisfy exchange (the union of the larger and smaller matchings has an augmenting path), so greedy gives the minimum total log-prime weight, equivalently the minimum product. A prime assigned to a singleton may incidentally strike more holes; that never harms a protected endpoint.

For any optimal certificate, process the primes in branch order and commit its chosen strike set if that set still hits at least two outstanding holes. Every other phase used by that certificate hits at most one of the holes left at the end. Those holes must admit a matching into the unused primes of that certificate. Conversely every branch plus matching gives a legal cover. This proves the exact enumeration. Pruning on the current product is safe, including during greedy assignment: once the next accepted factor would reach the incumbent, no later prime is cheaper.

To survive t deletions of used free primes, replace each outstanding hole by t+1 demands, subtracting any coverage from fixed factors immune to erasure. Branch on phases meeting at least two distinct residual holes, decrement each affected demand once, then use one token per residual demand in the matching graph. One prime can match at most one token. The same exchange proof still prices the residual tail, and a universally legal reservoir of size the summed demand suffices. This is robustness of a composite cover, not a Lucas decoder or a statement about the integer Gilbreath wall.

## Results

In the [original single-collar order](https://github.com/eliottcassidy2000/math/blob/fe5c66bf3e926b213bfa0fcafd9e2a3b5cabc572/research/gilbreath-six-twelve-sharp-composite-cover-cutoffs.md), extremal words one, three and four use the published full primorial at their cutoffs. Words two and five globally minimize at 59#/11. The observed longest single collar and both 6/12 aliases globally minimize at 31#. The replay applied only the proved reservoir cutoff and checked every returned witness. None of these certificates asserts actual consecutive primes.

```js
const output=console.log;
function exact(E,H){
 const D=Math.max(...H.flatMap(h=>[...H,...E].map(z=>Math.abs(h-z)/2)));
 const P=[2,3]; for(let p=5;P.filter(q=>q>D&&q>=5).length<H.length;p+=2)if(!P.some(q=>p%q===0))P.push(p);
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const G=P.slice(2).map(p=>{let m=new Map;for(let i=0;i<H.length;i++){
  let r=H[i]%p;if(!E.some(e=>e%p===r))m.set(r,(m.get(r)||0)|(1<<i));}
  const o=[...m.values()];return {p,any:o.reduce((a,b)=>a|b,0),multi:o.filter(x=>pc(x)>1)};});
 const M=G.map((g,i)=>i).filter(i=>G[i].multi.length), used=G.map(()=>false), chosen=[];
 let best=null,witness=null,nodes=0;
 function finish(left,c){
  if(!left){best=c;witness=[...chosen];return;}
  const match=H.map(()=>-1);let k=pc(left),seen=0;
  function aug(i){
   let o=G[i].any&left&~seen;while(o){const b=o&-o;o^=b;if(seen&b)continue;
    seen|=b;let h=31-Math.clz32(b);
    if(match[h]<0||aug(match[h])){match[h]=i;return true;}}
   return false;}
  for(let i=0;i<G.length;i++)if(!used[i]&&(G[i].any&left)){
   const p=G[i].p;if(best!==null&&c*BigInt(p)>=best)return;
   seen=0;if(aug(i)){c*=BigInt(p);if(!--k){
     best=c;witness=[...chosen,...match.flatMap((j,h)=>j<0?[]:[[G[j].p,H[h]%G[j].p]])];return;}}}
 }
 function visit(i,left,c){
  nodes++;if(best!==null&&c>=best)return;
  if(!left||i===M.length){finish(left,c);return;}
  const j=M[i],p=G[j].p;
  for(const m of G[j].multi)if(pc(m&left)>1){
   used[j]=true;chosen.push([p,H[31-Math.clz32(m&-m)]%p]);
   visit(i+1,left&~m,c*BigInt(p));chosen.pop();used[j]=false;}
  visit(i+1,left,c);
 }
 visit(0,(1<<H.length)-1,6n);
 if(!witness||witness.some(([p,r])=>E.some(e=>e%p===r))
   ||H.some(h=>!witness.some(([p,r])=>h%p===r))
   ||new Set(witness.map(x=>x[0])).size!==witness.length
   ||witness.reduce((a,[p])=>a*BigInt(p),6n)!==best)throw Error("bad witness");
 return [String(best),nodes];
}
const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","22111212","1212221","1222121"];
const expected=["614889782588491410","174796395468564785370","614889782588491410","13082761331670030","174796395468564785370","200560490130","200560490130","200560490130"];
W.forEach((word,i)=>{
 let E=[0,4];for(const a of word)E.push(E.at(-1)+6*Number(a));
 let H=Array.from({length:E.at(-1)/2},(_,j)=>2*j+2).filter(x=>!E.includes(x)&&x%3!==2);
 const [v,nodes]=exact(E,H);if(v!==expected[i])throw Error([word,v]);output([word,v,nodes]);
});
```
