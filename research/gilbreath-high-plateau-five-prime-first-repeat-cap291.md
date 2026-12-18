# The five-prime high-plateau wheel first repeats at cap 291

After the [first repeat at cap 153 modulo 3·5·7·11](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md), add 13. The exact least cap allowing an indefinitely repeatable high plateau is **291** modulo 3·5·7·11·13. The only first-row height pair at this cap is **(15,162)** (second-row height 147). The replay constructs a **180-gap** cycle advancing **60,060** in prime units. Adding 17 chops this *specific repeated word* to at most **106 half-gaps**, attained over wheel phases. This last number is not a full six-prime wheel cutoff. No actual prime realization is asserted.

## Why the new search is small enough

Let the half-gaps lie in [1,H] and their differences alternate a,b=a+c, with c>=H/2. Use the [mod-3 signed pair lemma](https://github.com/eliottcassidy2000/math/commit/deb789cfade6e709f21ba9678205ebf66a626905). If 3 does not divide a, every cycle is a literal four-gap rail in the integers: both signed small steps on a returning reduced cycle cancel. For an indefinitely repeated four-gap word, every odd wheel prime must divide its advance, since otherwise the period origins run through every residue. Here the advance is twice the sum of four half-gaps and at caps <=291 the sum is strictly below the five-prime wheel product. No such rail can survive.

If 3 divides a (including a=0), a complete mod-3 cycle forces the low address and b also divisible by 3. Divide all half-gaps and heights by 3, and multiply the endpoint coordinate modulo the other primes by the inverse of 3. Modulo 3 one can fix any nonzero class independently. Thus for the remaining cycle search the wheel is 5·7·11·13 and the cap becomes floor(H/3). At fixed c the permitted cap is at most 2c, so the replay tests min(C,2c), enlarging the graph only when seeking a bound for all caps up to C. Scaling back preserves the high-plateau condition.

Use the earlier exact two-gap fold: states have low address x in [1,H−b], strip s, and current residue r. A small step to y=x±a reads x+sb then y+sb, checking both new endpoints, and the subsequent forced b-step flips strips. Every original cycle can be so represented; every folded cycle lifts exactly. It suffices to begin cycle detection in the low strip, since every folded edge flips strips. Test the projection on 5·7·11 first: a genuine cycle must project to a closed walk there, so pairs with no old cycle need not be checked on the larger wheel.

At normalized cap 96 only 24 height pairs even reach the five-prime lift test, and none survives. At normalized cap 97, only (a,c)=(5,49) survives. Multiplying by 3 gives the asserted cap and pair. The full-word replay checks both alternating heights, every marked residue, closure, and the first new-prime bound. For the 17 test, one sweep of length 17 times the period gives the full forbidden clock and two sweeps include every wrapped survivor; varying the initial residue checks all CRT lifts of the initial five-prime mark.

```js
function run(C){
const W0=385,W=5005;
function setup(W){const U=[],R=new Uint8Array(W);
for(let i=0;i<W;i++)if(i%5&&i%7&&i%11&&(W===385||i%13)){R[i]=1;U.push(i);}
const Q=Array.from({length:C+1},(_,g)=>Uint16Array.from({length:W},(_,r)=>(r+2*g)%W));
const S=new Uint8Array(2*C*W);return function(H,a,c,want=false){
let b=a+c,L=H-b;if(L<=a)return null;S.fill(0,0,2*L*W);let stack=[],cyc=null;
function go(x,s,r){const i=(s*L+x-1)*W+r;if(S[i]===2)return false;
if(S[i]===1){if(want)cyc=stack.slice(stack.findIndex(x=>x[0]===i)).map(x=>x.slice(1));return true;}
const v=Q[x+s*b][r];if(!R[v]){S[i]=2;return false;}
S[i]=1;if(want)stack.push([i,x,s,r]);
const y=x+a;if(y<=L){const w=Q[y+s*b][v];if(R[w]&&go(y,1-s,w))return true;}
if(a&&x-a>=1){const w=Q[x-a+s*b][v];if(R[w]&&go(x-a,1-s,w))return true;}
if(want)stack.pop();S[i]=2;return false;}
for(let x=1;x<=L;x++)for(const r of U)if(go(x,0,r))return want?cyc:true;
return null;};}
const old=setup(W0),full=setup(W);let hi=C+1,win=[],candidates=0;
for(let c=1;c<C&&c+1<=hi;c++)for(let a=0;2*a<c&&c+a<hi;a++){
const H=Math.min(2*c,C,hi);
if(!old(H,a,c))continue;candidates++;
if(!full(H,a,c))continue;
let l=c+2*a+1,h=H;while(l<h){const m=(l+h)>>1;if(full(m,a,c))h=m;else l=m+1;}
if(l<hi){hi=l;win=[];} const cyc=full(hi,a,c,true);const gaps=cyc.flatMap(([x,b],i)=>[3*(x+b*(a+c)),3*(cyc[(i+1)%cyc.length][0]+b*(a+c))]);win.push({a,c,gaps,r:cyc[0][2]});
}
return {C,hi,win,candidates};}
const below=run(96), at=run(97);
if(below.candidates!==24||below.win.length||at.hi!==97||
 at.win.length!==1||at.win[0].a!==5||at.win[0].c!==49)throw Error('cap');
const w=at.win[0],g=w.gaps,N=g.length,W=15015;
let r=3*w.r+5005, advance=g.reduce((s,x)=>s+2*x,0);
if(N!==180||advance!==60060||advance%W||Math.max(...g)!==291)throw Error('period');
for(let i=0;i<N;i++){
 if([3,5,7,11,13].some(p=>r%p===0))throw Error('prime wheel');
 const h=Math.abs(g[(i+1)%N]-g[i]),j=Math.abs(g[(i+2)%N]-g[(i+1)%N]);
 if(![15,162].includes(h)||j!==177-h)throw Error('difference');
 r+=2*g[i];
}
let ceiling=0;
for(let r=0;r<17;r++){
 let v=r,run=0;
 for(let j=0;j<=2*17*N;j++){
  run=v%17?run+1:0;ceiling=Math.max(ceiling,run-1);v+=2*g[j%N];
 }
}
if(ceiling!==106)throw Error('17 cutoff');
console.log({below,at,ceiling});
```

## Archive transfers

- [Pisano digit-clock replay](https://github.com/eliottcassidy2000/math/commit/56ac86f48e983c77daf025f936631421d1f22a73): a projected clock can only reject candidates; forward lifting retains the full endpoint record.
- [Berggren voltage and Moore observer](https://github.com/eliottcassidy2000/math/commit/fca5da7592ce96637934611b78a94faa61ec624f): a modular return is meaningful only after keeping the physical transport and its phase.
- [All-depth admissible plateaux](https://github.com/eliottcassidy2000/abstract-structures/commit/9d12c24070e4871a2ddaf1f9ad8a4d94b002af45): changing the allowable cap changes what a wheel-only argument can exclude. The present cycle detection neither realizes consecutive primes nor constrains the leading Gilbreath boundary.
