# Disclosed pre-play outages of installed shift menus

The [installed-menu optimization](https://github.com/eliottcassidy2000/math/blob/3bdd09a98ddce6b46718e24b71012df17fc43e41/research/gilbreath-six-chunk-mixed-fault-adaptive-installed-menus.md) prices how many shift names must be installed to achieve a specified adaptive read horizon. Add a different fault: after installing the menu, an adversary disables up to d shift names **before play**, and names them. The strategy can be chosen after seeing those outages. The original flagged shift erasures during play and hidden prime-label losses still apply on top of them.

At the fixed read horizons below, entries give (least installed shifts, number of minimizing menus). A dash means impossible even with all 16 installed.

| Prime ceiling | In-play shift / prime losses | Horizon | No outage | 1 outage | 2 outages | 3 outages |
|---:|---:|---:|---:|---:|---:|---:|
|149|2 / 1|9|(12,3)|(16,1)|–|–|
|12037|3 / 3|10|(13,19)|–|–|–|
|179902501|3 / 3|7|(13,2)|–|–|–|
|179902501|3 / 3|8|(9,53)|(11,115)|(12,2)|(15,3)|
|Uncapped|3 / 3|7|(8,58)|(9,1)|(11,1)|(13,1)|

In particular all 16 installed shifts do **not** guarantee seven reads with one disclosed outage at the smallest ceiling that permits seven reads without one. Allowing eight reads restores resilience with eleven installed shifts. Uncapped, the unique nine-shift one-outage menu at horizon seven is {2,42,54,68,120,144,200,228,270}.

## Why a Boolean-lattice erosion is exact

For one ceiling and the original mixed-fault budgets, let W_0(U) be one iff the installed set U wins the finite adaptive game within the specified horizon. This winning family is upward closed: an additional installed option may always be ignored. Define recursively
```
W_(d+1)(U) = W_d(U) AND (AND_(i in U) W_d(U−{i})).
```
The recurrence characterizes success after at most d+1 disclosed outages by exposing one before the others. The inclusion of W_d(U) also permits no additional outage. Thus it is sufficient to solve the adaptive recurrence once per installed menu. Success at the remaining menu has its own witnessing strategy; no common policy chosen before the outages is assumed.

## Replay addition

In the linked installed-menu replay, use this in place of the return at the end of `menus`, leaving the adaptive recurrence intact:
```js
let W=new Uint8Array(65536);
for(let u=1;u<65536;u++)if(lim[u]>f&&ok(0,u,horizon,e))W[u]=1;
const out=[];
for(let d=0;d<=3;d++){
 let min=17,hit=[];
 for(let u=1;u<65536;u++)if(W[u]){
  if(pc[u]<min){min=pc[u];hit=[];}
  if(pc[u]===min)hit.push(unpack(u));
 }
 out.push([min,hit.length,hit[0]??[]]);
 const next=W.slice();
 for(let u=1;u<65536;u++)if(W[u])for(let w=u;w;w&=w-1)
  if(!W[u^(w&-w)]){next[u]=0;break;}
 W=next;
}
return out;
```
Call it as `menus(cap,e,f,horizon)` with the five table rows instead of the original assertions. The computation concerns the fixed 62-word game and does not imply an infinite prime-wall result.
