# One calibration at three widths: exact period/override frontiers

For the common fixed bit on slots 4, 9, 10 in widths 10, 13, 15, respectively, the [period-15 shared calibration](https://github.com/eliottcassidy2000/math/blob/2b857984bdbbe2cfa7e1b5e9f7440a7f6633629a/research/heraclitus-gilbreath-one-common-bit-widths-ten-thirteen-fifteen.md) has four exceptions. Increasing the period yields the following sharp tradeoff:

| Allowed starts for a pair of candidate tapes | Nondominated (period, number of literal overrides) |
|---|---|
| Shared at each wheel prime | (15,4), (105,2) |
| Separate at each wheel prime | (15,4), (105,3) |

In each row the minimum-override periods are exactly the multiples of 105. This is a statement about the wheel models, not about actual prime windows.

## Rules at 105

Start from output one on the six residues 2,3,6,7,8,10 modulo 15. With shared starts, turn **off the class 6 mod 105** and **on the class 12 mod 105**, and then override only 2 to zero and 16 to one. With separate starts, turn off 6 mod 105, retain the literal override at 12, and override 2 and 16 as before. The two rules change no value at the original literal overrides; they modify only additional values in the two narrow classes.

The width-ten free gap is 3 mod 15 and cannot see either modified class. At width thirteen and fifteen the exact first-hit prefix reduction leaves at least one pinned value at the observed slot. For a hypothetical new conflict, the free value must lie in a modified class and have the same new color as the pin. Test that class mod 3,5,7 on the same formal tape. None survives even with separate starts at the class 6 modification; none survives with shared starts at the class 12 modification. This transfers the [four-gram period-versus-exceptions result](https://github.com/eliottcassidy2000/math/blob/d51f25947600ed3fb336a9585ada174c182d74ce/research/gilbreath-fourgram-period-exception-frontier-shared-vs-separate.md) without allowing the other widths to create new conflicts.

## Exact lower bound

Exceptions 2 and 16 individually cannot be removed at any period, by the [five-gram](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md) and [four-gram pump](https://github.com/eliottcassidy2000/math/blob/d51f25947600ed3fb336a9585ada174c182d74ce/research/gilbreath-fourgram-period-exception-frontier-shared-vs-separate.md). The latter also forces 12 with separate starts, at any period. The least period, independently of exception count, is 15 by the four-gram bound.

The seven actual colors (2,4,6,8,10,12,16) obey the literal edges (4,10),(6,8),(6,12), all common-wheel. Supplement these with unbounded families obtained from the marked templates of all three widths. Symbolic affine folding certifies their unequal depths before the final slot for all sufficiently large positive values. At each prime through 31 the variable slot may take any residue admitted by that family's local masks; a free common tail is checked jointly within each prime. Larger primes have more residues than the two tapes have points. CRT therefore gives genuine unbounded families of wheel-admissible tapes for each allowed product of local phases.

For an eventual period d, two families with overlapping residues at every prime of gcd(d,31#) force their literal anchors to have the same color. A family reaching a nonexceptional literal's residue at those primes forces the opposite color. The exact constraint test excludes every d<105 with at most three exceptions, even if the third is any named literal, and excludes every d not divisible by 105 with the minimum exception set in either model. The prime 2 puts no restriction on half-gap phase, so the last assertion only needs the squarefree odd divisors of 31#. For d below 105 the replay additionally checks coincidences between literal classes at the actual d. Finite extra exceptions at unnamed values cannot change any of these constraints on unbounded families.

## Replay

Load the 36 templates as K from [the four-gram replay](https://github.com/eliottcassidy2000/math/blob/d51f25947600ed3fb336a9585ada174c182d74ce/research/gilbreath-fourgram-period-exception-frontier-shared-vs-separate.md) (take [...keep.values()]), and the 22 templates as R from [the five-gram replay](https://github.com/eliottcassidy2000/math/blob/3fea0765d336d08c940fc0f5a37f38c06815c32d/research/gilbreath-fivegram-slot-ten-sharp-ordered-quantizers.md). The short sibling trigram pattern is inserted directly. Literal tapes for the three edges are in the cited four-gram replay.

```js
function families(K,R,JOINT){
const P=[2,3,5,7,11,13,17,19,23,29,31], M=new Map;
const depth=A=>{let j=0;while(A.length&&A[0][0]===0&&A[0][1]===1){A=A.slice(1).map(([m,b],i)=>{let a=m-A[i][0],c=b-A[i][1];return a<0||a===0&&c<0?[-a,-c]:[a,c];});j++;}return j;};
const wheel=(a,b,p,J)=>{const m=w=>{let t=0,h=1n;for(const x of w){t=(t+2*x)%p;h|=1n<<BigInt(t);}return h;};const x=m(a),y=m(b),q=(1n<<BigInt(p))-1n;return J?(x|y)!==q:x!==q&&y!==q;};
function F(K,slot,J){
 for(const [a,b,V] of K){
 const free=[a[slot],b[slot]].filter(i=>V[i]==null);if(!free.length)continue;if(free.length!==1)throw Error("double");
 const z=free[0],r=V[a[slot]===z?b[slot]:a[slot]],w=V.findIndex((v,j)=>v==null&&j!==z);if(w>=0&&a.slice(0,-1).includes(w))throw Error("interior");
 const d=a=>depth(a.slice(0,-1).map(i=>i===z?[1,0]:[0,V[i]]));if(d(a)===d(b))continue;
 const S=P.map(p=>[...Array(p).keys()].filter(v=>{
 const Q=V.slice();Q[z]=v;
 if(w<0)return wheel(a.map(i=>Q[i]),b.map(i=>Q[i]),p,J);
 for(let j=0;j<p;j++){Q[w]=j;if(wheel(a.map(i=>Q[i]),b.map(i=>Q[i]),p,J))return true;}return false;
 }));
 if(S.every(x=>x.length))(M.get(r)??(M.set(r,[]),M.get(r))).push({a,b,V,w,z,S,slot});
 }
}
F(K,8,JOINT);F(R,9,JOINT);
const x=[1,2,4,6,0,2,4,0,2,1],y=[1,2,4,0,2,4,6,0,2,1];F([[[0,1,2,3,4,1,2,4,1,0],[0,1,2,4,1,2,3,4,1,0],[1,2,4,6,null]]],3,JOINT);
return [P,[...M]];}
function patch(K,R,JOINT){
const P=[2,3,5,7,11,13,17,19,23,29,31], M=new Map;
const depth=A=>{let j=0;while(A.length&&A[0][0]===0&&A[0][1]===1){A=A.slice(1).map(([m,b],i)=>{let a=m-A[i][0],c=b-A[i][1];return a<0||a===0&&c<0?[-a,-c]:[a,c];});j++;}return j;};
const wheel=(a,b,p,J)=>{const m=w=>{let t=0,h=1n;for(const x of w){t=(t+2*x)%p;h|=1n<<BigInt(t);}return h;};const x=m(a),y=m(b),q=(1n<<BigInt(p))-1n;return J?(x|y)!==q:x!==q&&y!==q;};

const f=x=>x===12||x===16||![2,6].includes(x)&&[2,3,6,7,8,10].includes(x%15);
const rows=[];
for(const [L,i] of [[K,8],[R,9]])for(const [a,b,V] of L){let z=[a[i],b[i]].find(j=>V[j]==null);if(z===undefined)continue;const r=V[a[i]===z?b[i]:a[i]],w=V.findIndex((v,j)=>j!==z&&v==null);
  for(const [x,newBit] of JOINT?[[6,false],[12,true]]:[[6,false]])if(f(r)===newBit){const tests=[3,5,7].every(p=>{const Q=V.slice();Q[z]=x%p;if(w<0)return wheel(a.map(i=>Q[i]),b.map(i=>Q[i]),p,JOINT);for(let j=0;j<p;j++){Q[w]=j;if(wheel(a.map(i=>Q[i]),b.map(i=>Q[i]),p,JOINT))return true;}return false;});if(tests)rows.push([i,r,x,a,b,V]);}
}
return rows;}
function constraintFactory(P,T){
const N=[2,4,6,8,10,12,16], L=[[4,10],[6,8],[6,12]], ids=x=>N.indexOf(x);
function options(M,except){
 const F=L.map(([a,b])=>[ids(a),ids(b),1]);const g=P.map(p=>M%p===0);
 for(const [a,A] of T)for(const [b,B] of T)if(a<b&&A.some(x=>B.some(y=>x.S.every((S,i)=>!g[i]||S.some(v=>y.S[i].includes(v))))))F.push([ids(a),ids(b),0]);
 for(const [a,A] of T)for(const b of N)if(!except.includes(b)&&A.some(x=>x.S.every((S,i)=>!g[i]||S.includes(b%P[i]))))F.push([ids(a),ids(b),1]);
 for(const a of N)for(const b of N)if(a<b&&!except.includes(a)&&!except.includes(b)&&(b-a)%M===0)F.push([ids(a),ids(b),0]);
 return [...Array(1<<N.length).keys()].filter(v=>F.every(([a,b,c])=>(((v>>a)^(v>>b))&1)===c));
}
return options;}
for(const J of [true,false]){
 if(patch(K,R,J).length)throw Error('new conflict');
 const [P,F]=families(K,R,J), works=constraintFactory(P,F);
 for(let d=1;d<105;d++)for(const patch of [0,4,6,8,10,12])
   if(works(d,[2,16,patch]).length)throw Error('shorter clock');
 const primes=P.slice(1), D=primes.reduce((a,p)=>[...a,...a.map(v=>v*p)],[1]);
 for(const d of D)if(d%105&&works(d,J?[2,16]:[2,12,16]).length)throw Error('missing divisor');
 if(!works(105,J?[2,16]:[2,12,16]).length)throw Error('105 unavailable');
}
```
