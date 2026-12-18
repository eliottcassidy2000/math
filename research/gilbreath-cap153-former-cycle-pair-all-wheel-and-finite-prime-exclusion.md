# The former cyclic height pair has all-wheel length 52 but no actual 52-gap run through 9×10^15

At cap 153 the [unique formerly cyclic rail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md) has first-row heights 15 and 96. The five-prime wheel through 13 admits 57 gaps. Adding 17 cuts its exact length to **52**. At that length there are exactly two half-gap words, reversals of each other. Both survive every additional prime wheel, but neither can be a consecutive-prime run with starting prime at most 9×10^15. Thus the actual length in this parameter pair is at most **51** through that bound. No global bound over the other height pairs at cap 153 is claimed.

Use state (current endpoint mod 15015, next half-gap h, phase), with allowed signed moves ±15 and ±96 alternating. The five-wheel graph is acyclic; its memoized longest continuation immediately prunes shorter starts. Add prime 17 by carrying the physical start-residue mask along the SAME path, rejecting an offset only when every possible start has been exhausted. The counts of five-wheel starts with possible lengths 57,56,55,54,53,52 are 8,24,56,96,132,188; none at lengths 53 and higher survives the extra prime. At 52 there are eight surviving paths with marked five-wheel starts and just two unmarked words. Their span in original prime units is 8400. An orientation passes the full wheel since its missed-residue counts at 17,19,23,29,31,37,41,43,47,53 are respectively 1,1,1,2,3,9,9,12,12,17; larger primes cannot be covered by only 53 endpoints. Reversal changes every relative offset to its span complement and preserves these counts.

For each word, CRT through 31 leaves 24 residue classes modulo 200560490130. In starts >10,000 and ≤9×10^15 that gives 1,076,984 candidates per orientation. Through prime 499 none survives. All smaller starting addresses are checked directly by trial division of the endpoints. For starts from 18 through 10,000 the word check suffices; starts ≤17 cannot contain 52 gaps with these heights: the odd-prime starts 3,5,7,11,13,17 have initial half-gap differences all below 15 (the start at 2 is not an odd-prime half-gap word). No intervening-prime test is needed, since a listed endpoint is already composite. Every integer in the finite replay lies below 2^53.

```js
const H=153,W=15015, ok=new Uint8Array(W),good=[];
for(let r=0;r<W;r++)if(r%3&&r%5&&r%7&&r%11&&r%13){ok[r]=1;good.push(r);}
const B=new Uint8Array(2*(H+1)*W);let look=0,peak=0;
const id=(r,h,s)=>(s*(H+1)+h)*W+r;
function dp(r,h,s){const i=id(r,h,s),v=B[i];if(v===255)throw Error('cycle');if(v)return v-1;B[i]=255;
const q=(r+2*h)%W;if(!ok[q]){B[i]=1;return 0;}const a=s?96:15;let k=1;
if(h+a<=H)k=Math.max(k,1+dp(q,h+a,1-s));if(h-a>0)k=Math.max(k,1+dp(q,h-a,1-s));B[i]=k+1;return k;}
for(const r of good)for(let h=1;h<=H;h++)for(let s=0;s<2;s++)peak=Math.max(peak,dp(r,h,s));
if(peak!==57)throw Error('base '+peak);
function add(ps){
const moves=[],tot=Array.from({length:ps.length},()=>0),hits=[];
let max=0,tries=0;
function run(target){
 let n=0,surv=0;const distinct=new Set;let wit=null;
 function go(r,h,s,k,at,ms,used){
 const q=(r+2*h)%W;let X=[];
 for(let j=0;j<ps.length;j++){const p=ps[j],x=(at+2*h)%p,y=(ms[j]&~(1<<((p-x)%p)));if(!y)return;X.push(y);}
 moves[used]=h;
 if(k===1){surv++;distinct.add(moves.slice(0,used+1).join(','));wit??={r0:r0,h0:h0,s0:s0,word:moves.slice(0,used+1),masks:X};return;}
 const a=s?96:15;
 if(h+a<=H&&dp(q,h+a,1-s)>=k-1)go(q,h+a,1-s,k-1,at+2*h,X,used+1);
 if(h-a>0&&dp(q,h-a,1-s)>=k-1)go(q,h-a,1-s,k-1,at+2*h,X,used+1);
 }
 let r0,h0,s0;for(r0 of good)for(h0=1;h0<=H;h0++)for(s0=0;s0<2;s0++)if(dp(r0,h0,s0)>=target){
 n++;go(r0,h0,s0,target,0,ps.map(p=>(1<<p)-2),0);}
 return {target,n,surv,distinct:distinct.size,wit,words:[...distinct]};
}
for(let L=peak;L>=1;L--){let z=run(L);hits.push(z);if(z.surv)break;}return hits;
}
const ans=add([17]).at(-1), words=ans.words.map(w=>w.split(',').map(Number)); if(ans.target!==52||ans.surv!==8||words.length!==2||words[0].slice().reverse().join(',')!==words[1].join(','))throw Error('52 census');
const P=[];
for(let n=2;n<=10000;n++)if(P.every(p=>p*p>n||n%p))P.push(n);
const inv=(a,p)=>{for(let x=1;x<p;x++)if(a*x%p===1)return x;throw Error('inverse');};
for(const w of words){const E=[0];for(const x of w)E.push(E.at(-1)+2*x);
const allowed=P.map(p=>{const a=Array(p).fill(1);for(const e of E)a[(p-e%p)%p]=0;return a;});
let M=1,A=[0];for(let j=0;P[j]<=31;j++){const p=P[j],a=allowed[j],b=inv(M%p,p),C=[];
for(const x of A)for(let z=0;z<p;z++)if(a[z])C.push(x+M*((((z-x%p)*b)%p+p)%p));M*=p;A=C;}
let raw=0,after499=0,after10000=[],small=[];
for(const r of A)for(let v=r;v<=9e15;v+=M)if(v>10000){raw++;if(P.every((p,j)=>p>499||allowed[j][v%p])){after499++;if(P.every((p,j)=>allowed[j][v%p]))after10000.push(v);}}
function isp(v){return v>=2&&P.every(p=>p*p>v||v%p);}for(let v=2;v<=10000;v++)if(E.every(e=>isp(v+e)))small.push(v);
if(M!==200560490130||A.length!==24||raw!==1076984||after499||small.length)throw Error('prime ceiling'); console.log({M,res:A.length,raw,after499,small});
}
```

The distinction is exact here: a named path that passes *every* local wheel need not occur at any of the starts in a large finite range. This is a high depth-two plateau calculation, not a result about the leading Gilbreath boundary.
