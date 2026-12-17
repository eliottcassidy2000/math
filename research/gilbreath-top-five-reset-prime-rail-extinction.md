# Extinction of complete prime rails from the top five Gilbreath reset endpoints

Extend the [top-two language](gilbreath-top-two-reset-regular-language-and-prime-rail.md). From (2,3), allow only increasing prime appends among S+1,S−1,...,S+3−2k, with S the edge sum. Require wall height 1 and suffix completeness after each append. The exact maximum numbers of appends for k=2,3,4,5 are 4,6,10,15; the counts at maximum depth are 1,1,2,1. The only deepest top-five rail is (2,3,5,7,11,13,17,23,29,37,53,97,227,593,1553,3917,9461). Check each finite level until it is empty; thereafter no branch can return. Dropping only suffix completeness lets the top-three rails reach seven appends instead of six; at least thirteen top-four rails then pass through twenty appends. Thus exact wall survival and preservation of its sufficient certificate are different. This is a constrained prime-subsequence result, not a result for the true consecutive-prime wall.

```js

const app=(r,q)=>r.reduce((z,x)=>z.concat(Math.abs(z.at(-1)-x)),[q]);
function comp(e){let u=2;for(let j=e.length-2;j>0;j--){if(e[j]>u)return false;u+=e[j]}return true;}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
function run(k,max=12){let Q=[[[2,3],[3,1],[]]], deepest=[];for(let d=1;d<=max;d++){
 let N=[];for(let [w,r,h] of Q){let S=r.reduce((s,x)=>s+x,0);for(let a=0;a<k;a++){let p=S+1-2*a;if(p<=w.at(-1)||!prime(p))continue;const e=app(r,p);if(e.at(-1)===1&&comp(e))N.push([w.concat(p),e,h.concat(a)]);}}if(!N.length)return {dead:true,d,deepest};deepest=N;Q=N;
 }return {dead:false,d:max,deepest};}
for(const [k,d,n] of [[2,5,1],[3,7,1],[4,11,2],[5,16,1]]){
 const q=run(k,20);
 if(!q.dead||q.d!==d||q.deepest.length!==n)throw Error([k,q]);
}
```
