# Dead prefixes and a one-step catch-up at caps 512 and 1024

An extension of the [first cap-512 dead-prefix census](https://github.com/eliottcassidy2000/math/blob/2383933dc96980660862065ae39f31115baf245a/research/gilbreath-odd-wall-sharp-reset-dead-prefix-at-cap-512.md) and the [exact odd interval register](https://github.com/eliottcassidy2000/math/blob/4e968f8b2ec9911b959c377612d16c2510bd3358/research/gilbreath-cap-sixteen-ordered-reset-obstruction-and-arbitrary-delay.md). This is a physical capped-tape result, not a bound on the leading prime wall.

## A two-slice certificate

At a dyadic cap C, keep physical prefixes with the unique fastest driver word C/2,C/4,…,4. These leave exactly the two candidate wall heights 1 and 3. Store E=(e_1,…,e_t), the suffix apices from shortest to longest. A top append x has successive fold values x, |x−e_1|, …, and this entire column becomes the next suffix register. Its last value c is the next driver. The reachable c for x in [0,C]_even is **one full even interval**. Propagate its two endpoints: on a fold about even d the lower endpoint is 0 when d lies in the interval and the distance to the nearer endpoint otherwise. The upper endpoint is the farther distance. The same formula with the initial interval [2,C]_even tests strictly positive appends. Inverting exactly to enumerate all x uses d±z at each reverse fold, with duplicate branches at z=0 removed.

If the prefix is dead, c≠2 for any first append. Driver 0 or c≥4 leaves a pair at distance two with midpoint |c−2|. For recovery at the next tap it is necessary and sufficient that the interval computed from the **new** suffix register contains |c−2|. A successful second append resets the wall at 1. Thus the second test cannot just reuse the old target 2.

## 512: every eighth input allows a ninth-step repair

There are 102,488 seven-tap optimal prefixes; 6 cannot take the ideal eighth driver. For every one of those six, and **every** legal eighth input, a ninth input can merge the wall, with at least four strictly positive choices. So depth 9 is exact from all six blocked prefixes, including with strictly positive continuation. But no predeclared menu of even **two** ninth inputs suffices for all eighth inputs on any of the six. The new column matters.

For the six dead prefixes in the order printed by the replay, the least one-shot appended value if the cap is waived on that one input is
 
    690, 666, 674, 554, 546, 570.
 
The exact numbers of ordered in-cap two-input repairs are
 
    3780, 3792, 4005, 3780, 3792, 4005.
 
The counts pair by complementing the full top tape in 512. Complement keeps its first midpoint label 256 unchanged and preserves every higher row of differences.

## 1024: a robust/nonrobust split

There are 4,264,136 fastest physical eight-tap prefixes at cap 1024; **1,572** fail to extend to the ideal ninth tap. Every blocked prefix can nonetheless be rescued at the tenth tap if both new inputs can be chosen. Only **630** can do this after *every* allowable ninth input, even with a positive final input. The other 942 can be pushed into a second failure by a bad ninth input, with up to 304 forbidden ninth inputs on a single prefix. For example a dead suffix register from an eight-tap prefix is (372,348,636,180,36,36,12,4). Input 496 gives driver 144, so the next target is 142. But its complete available driver interval is [0,140]; no final input can repair that choice. These are exact continuation properties, not estimates of prime-gap behavior.

## Replay

```js
function census(C,emit){
 const h=Math.log2(C)-1,buf=new Int32Array((h+1)*(h+1));
 let live=0,dead=0,hist={},prefixes=0;
 function f(t){
  const p=(h+1)*t; let l=0,u=C;
  for(let i=0;i<t;i++){const d=buf[p+i];const L=d<l?l-d:d>u?d-u:0;u=Math.max(Math.abs(l-d),Math.abs(u-d));l=L}
  const target=C/2**(t+1);
  if(t===h-1){prefixes++;if(l>target||u<target){dead++;if(emit)emit(Array.from(buf.slice(p,p+t)),l,u);const k=l+":"+u;hist[k]=(hist[k]??0)+1;}else live++;return;}
  if(l>target||u<target)return;
  function inv(j,y){
   if(j<0){const np=p+h+1;buf[np]=y;for(let i=0;i<t;i++){y=Math.abs(y-buf[p+i]);buf[np+i+1]=y}f(t+1);return;}
   const d=buf[p+j];if(d+y<=C)inv(j-1,d+y);if(y&&d-y>=0)inv(j-1,d-y);
  }
  inv(t-1,target)
 }
 f(0);return {C,live,dead,prefixes,hist}
}function rr(C,E){
 let rejected=0,posRejected=0,fixed=null;
 for(let v=0;v<=C;v+=2){let c=v,y=[v];for(const d of E){c=Math.abs(c-d);y.push(c)}const q=c-2;let l=0,u=C;for(const d of y){const k=d<l?l-d:d>u?d-u:0;u=Math.max(Math.abs(l-d),Math.abs(u-d));l=k}if(q<l||q>u){rejected++;fixed??=[v,c,l,u];}
 l=2;u=C;for(const d of y){const k=d<l?l-d:d>u?d-u:0;u=Math.max(Math.abs(l-d),Math.abs(u-d));l=k}if(q<l||q>u)posRejected++;
 }return [rejected,posRejected,fixed]
}
const ck=x=>{if(!x)throw Error("check failed")};
for(const [C,n,d,robust,nonzero,allBad,maxBad] of [[512,102488,6,6,6,0,0],[1024,4264136,1572,630,630,0,304]]){
 let R=0,P=0,N=0,B=0;
 const out=census(C,E=>{
   const [bad,pos]=rr(C,E);
   if(!bad)R++;
   if(!pos)P++;
   if(bad===C/2+1)N++;
   B=Math.max(B,bad);
 });
 ck(out.prefixes===n&&out.dead===d&&R===robust&&P===nonzero&&N===allBad&&B===maxBad);
 console.log({C,n,d,robust,nonzero,allBad,maxBad});
}

const append=(E,x)=>{let z=[x];for(const d of E){x=Math.abs(x-d);z.push(x)}return z};
const pre=(E,k,C)=>{let a=[k];for(let j=E.length-1;j>=0;j--){let b=[];for(const y of a){if(E[j]+y<=C)b.push(E[j]+y);if(y&&E[j]-y>=0)b.push(E[j]-y)}a=b;}return a};
function rescue(E,C){
 const y=pre(E,2,Infinity);
 let total=0,firstInputs=0,best=null,bestSum=null,bestPositive=null;for(let v=0;v<=C;v+=2){const d=append(E,v),c=d.at(-1), a=pre(d,c-2,C);if(a.length){total+=a.length;firstInputs++;let w=Math.min(...a);if(!best)best=[v,w,c];if(!bestSum||v+w<bestSum[0]+bestSum[1])bestSum=[v,w,c];w=Math.min(...a.filter(j=>j>0));if(!bestPositive&&v&&w!==Infinity)bestPositive=[v,w,c]}}
 return {overshoot:y.length&&Math.min(...y),total,firstInputs,best,bestSum,bestPositive};
}

const examples=[[[256,384,192,288,48,504,324],[324,180,276,60,12,12,4]],[[256,384,192,288,48,488,316],[316,172,268,68,12,4,4]],[[256,384,192,288,48,488,308],[308,180,260,60,4,4,4]],[[256,128,320,224,464,8,188],[188,180,276,60,12,12,4]],[[256,128,320,224,464,24,196],[196,172,268,68,12,4,4]],[[256,128,320,224,464,24,204],[204,180,260,60,4,4,4]]];
const target=[690,666,674,554,546,570], count=[3780,3792,4005,3780,3792,4005], positive=[8,4,8,8,4,8];
for(let i=0;i<examples.length;i++){
 const [w,E]=examples[i];const f=rescue(E,512);
 ck(f.overshoot===target[i]&&f.total===count[i]&&f.firstInputs===257);
 const sets=[];
 for(let v=0;v<=512;v+=2){
   const d=append(E,v),a=pre(d,d.at(-1)-2,512);sets.push(a);
   ck(a.filter(x=>x>0).length>=positive[i]);
 }
 for(let x=0;x<=512;x+=2)for(let y=x;y<=512;y+=2)
   ck(sets.some(r=>!r.includes(x)&&!r.includes(y)));
 console.log(w,f);
}
```
