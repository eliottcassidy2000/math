# A fixed optimal guard can last 48 cold appends, then fail arithmetically

Take the [equal-depth-five word and its three cold extensions](./erdos-gilbreath-equal-first-hit-cold-extensions-exact-guard-moduli.md). The two marked starts are columns 0 and 3. Freeze a smallest free-wheel modulus and ask how far the word can extend under it, including a re-choice among all residues of that same modulus that originally guarded the prefix.

**Forced-move law.** A fixed residue r modulo M is not a menu of possible next required offsets. The next offset must be the least larger b with gcd(r+b,M)=1. A smaller offset is already blocked, and skipping that least unblocked site leaves an interloper without a divisor supplied by M. Hence every allowable continuation is forced until it ceases to be fully prime-tuple-admissible. At the first failed step, no alternate next offset can save that phase. Since any smaller modulus for an extension would guard the original prefix, every surviving step preserves exact minimality of the original modulus.

There is always an expiration: for any prime q not dividing M, a single surviving residue class modulo M, followed for q consecutive periods, covers all q classes. The first failing q can be found by exact residue counts during the forced path; primes larger than the current number of marks cannot fail yet.

| Frozen prefix endpoint | Minimum modulus | Number of valid phases | Additional admissible appends | First impossible required offset |
|---:|---:|---:|---:|---:|
|60|9,699,690|1|51|360 (mod 23)|
|64|9,699,690|1|50|360 (mod 23)|
|66|223,092,870|1|48|366 (mod 31)|
|70|588,153,930|3|1, 2, 2|84 (mod 11) in all phases|

The endpoint-66 prefix comes from appending half-gap 3. Its unique old phase 123,245,137 forces **48 additional cold appends**, up to endpoint 364. At each step *both newly exposed full apices* (one for each of starts 0 and 3, with their respective cone depths) have height at most 1. Their already established first hits at depth five and height 2 are unchanged. The next forced offset 366 fills the missing mod-31 class. By contrast, the cheaper wheel after endpoint 64 still has 50 admissible moves, but the third of those already has a new hot apex at the right mark. Thus arithmetic lifetime, cold-apex lifetime, and the historical first hit are separate.

For endpoint 70, the three exact phases are 46,800,727, 59,923,837 and 359,732,437. The first survives one append and the other two survive two; checking only the first optimal CRT certificate would understate the arithmetic lifetime. All statements concern guard and tuple admissibility, not occurrence on actual consecutive primes.

```js
const O=[0,4,10,12,22,30,36,42,46,60];
function factors(M){let f=[];for(let d=2;d*d<=M;d++)if(M%d===0){f.push(d);while(M%d===0)M/=d;}if(M>1)f.push(M);return f;}
function gcd(a,b){for(;b;)[a,b]=[b,a%b];return a;}
function residues(E,M){
 const J=Array.from({length:E.at(-1)/2},(_,i)=>2*i).filter(i=>!E.includes(i));
 const P=factors(M),F=(1<<J.length)-1,out=[];
 const A=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(x=>(r+x)%p)).map(r=>[r,J.reduce((z,x,i)=>z|(((r+x)%p===0)?1<<i:0),0)]));
 const suffix=[0];for(let i=A.length-1;i>=0;i--)suffix.unshift(suffix[0]|A[i].reduce((z,x)=>z|x[1],0));
 function dfs(i,r,m,P0){
   if((m|suffix[i])!==F)return;
   if(i===P.length){out.push(r);return;}
   for(const [s,z] of A[i]){let x=r;while(x%P[i]!==s)x+=P0;dfs(i+1,x,m|z,P0*P[i]);}
 }
 dfs(0,0,0,1);
 return out;
}
function apex(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0];}
function run(E,M,r){
 const B=E.slice();let i=0,firstHot=0;
 for(;;){
  let b=B.at(-1)+2;while(gcd(b+r,M)>1)b+=2;B.push(b);
  let q=2;for(;q<=B.length;q++){
   if(factors(q).join()!==String(q))continue;
   if(new Set(B.map(x=>x%q)).size===q)break;
  }
  if(q<=B.length)return [i,b,q,firstHot];
  i++;
  const w=B.slice(1).map((x,j)=>(x-B[j])/2);
  if(!firstHot&&Math.max(apex(w),apex(w.slice(3)))>1)firstHot=i;
 }
}
for(const [b,M,expected] of [
 [60,9699690,[[6848857,51,360,23,4]]],
 [64,9699690,[[6848857,50,360,23,3]]],
 [66,223092870,[[123245137,48,366,31,0]]],
 [70,588153930,[[46800727,1,84,11,0],[59923837,2,84,11,0],[359732437,2,84,11,0]]]
]){
 const E=b===60?O:[...O,b],A=residues(E,M).sort((a,b)=>a-b).map(r=>[r,...run(E,M,r)]);
 if(JSON.stringify(A)!==JSON.stringify(expected))throw Error("wheel expiry");
}
```
