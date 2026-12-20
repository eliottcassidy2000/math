# All minimum period-240 Brier classes exclude additive prime values

The [globally unique 18-prime inventory](./euler-brier240-global-unique-minimal-prime-inventory.md) makes it unnecessary to scan all 3,317,760 phase assignments. Let M be twice the guard product. In any such multiplicative cover, the guard divisibility conditions also cover both k−2^n and k+2^n: reverse the exponent modulo 240, for each sign. If an absolute additive value is prime, it equals a guard p, so k must be congruent to one of ±2^n±p modulo M. For n=0 the additive value is even and could only be prime at 2; the odd guard divisibility already excludes that. For n≥1 use n=1,…,240; using n=0 instead of n=240 would lose the required mod-two parity. Global sign reversal preserves coverability, so the screen only needs residues 2^n±p.

Exactly 8,570 candidate residues arise. Of these, 2,082 are units and only **11** admit a local signed power of two in every guard. Those 11 give the following counts of missed phases on the minus/plus sheets:
```
(15,64) five times; (64,15) four times;
(30,56) once; (56,30) once.
```
None is a cover. Thus **all 3,317,760 minimum period-240 classes** avoid prime values on both absolute additive rays. In each such progression sufficiently large positive members are both Brier and obstinate, and infinitely many are prime by Dirichlet since the classes are units. This screen certifies prime exclusion, not a general prime-power exclusion.

## Replay

```js
const G=[[3,2],[5,4],[17,8],[257,16],[7,3],[11,10],[31,5],[331,30],[151,15],[13,12],[41,20],[61681,40],[61,60],[1321,60],[4562284561,120],[241,24],[97,48],[673,48]];
const M=2n*G.reduce((s,x)=>s*BigInt(x[0]),1n),mod=x=>(x%M+M)%M;
const V=G.map(([q,d])=>{let p=BigInt(q),a=1n,L=[];for(let r=0;r<d;r++){L.push(a);a=a*2n%p;}return {p,d,L};});
const C=new Set;
for(let n=1;n<=240;n++)for(let {p} of V)for(let s of [-1n,1n])C.add(mod((1n<<BigInt(n))+s*p));
let unit=0,local=0,holes={};
for(const k of C){
 if(!(k%2n)||V.some(({p})=>!(k%p)))continue;unit++;let Q=[];
 for(let {p,d,L} of V){let r=null,t=null;for(let e=0;e<d;e++){let x=k*L[e]%p;if(x===1n)r=e;if(x===p-1n)t=e;}
  if(r===null&&t===null)break;Q.push([d,r,t]);}
 if(Q.length!==V.length)continue;local++;
 let h=[0,0];for(let e=0;e<240;e++)for(let s=1;s<=2;s++)h[s-1]+=+(!Q.some(g=>e%g[0]===g[s]));
 holes[h.join()]=(holes[h.join()]??0)+1;
}
if(C.size!==8570||unit!==2082||local!==11||holes["15,64"]!==5||holes["64,15"]!==4||
 holes["30,56"]!==1||holes["56,30"]!==1)throw Error("exception screen");
```
