# All four eight-prime panels pass every two-band suffix test

This is a restricted but global-over-prefixes check of the four [candidate panels at the joint optimum](https://github.com/eliottcassidy2000/math/blob/4395027959571dbb2a5ce293f6e65ea9a12efdc3/research/euler-row174-eight-prime-ceiling-four-possible-panels.md). Their common tests are {3,5,11,61,809,5897}, and the other tests are one of 7 or 2003 and one of 13 or 17. For **every** stop with a row 174 in the first 8,388,608 odd-prime half-gaps starting at 3, take histories that agree with the actual tape before its final two half-gaps. Every compatible choice of those two gaps has a binary row 174 for all four panels. No candidate endpoint is imposed. This rules out a two-band suffix obstruction outside the [verified jump window](https://github.com/eliottcassidy2000/math/blob/4576c6465ab42b28a9537d174b604ad940e8df2a/research/cauchy-gilbreath-row174-four-panels-online-jump-window.md) as well. It does not certify arbitrary histories for the replacement panels. Erdős independently [certifies arbitrary online histories](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) for the 7/13 panel alone.

| Two variable primes | Valid final-only edits | Valid edits of penultimate band, with either allowed final choice | Nonbinary rightmost cells |
|---|---:|---:|---:|
| 7, 13 | 1,889,148 | 1,270,315 | 0 |
| 7, 17 | 1,948,594 | 1,334,392 | 0 |
| 2003, 13 | 2,287,317 | 1,751,219 | 0 |
| 2003, 17 | 2,357,668 | 1,837,559 | 0 |

The two columns are disjoint: the first holds the previous gap fixed and changes the last; the other necessarily changes the previous gap. Positive half-gaps below three have no alternative. If the half-gap differs by d, the new prime position differs by 2d. For a penultimate change d and a last change e, test both altered endpoints, at offsets 2d and 2(d+e). Previous unchanged positions already pass. To check the whole target row under such a change, only the cells ending at the last two append positions can be affected; the penultimate cell is covered by the preceding single-edit check. The actual cells are binary by the known actual-prefix certificate.

## Short diagonals, no integer replacement by parity

Keep an exact diagonal up to its last nonbinary coordinate h. Values of the preceding diagonal deeper than h equal their Pascal parity because they really are binary. On the next diagonal use exact absolute differences. Once the calculation has passed the last nonbinary input on the previous diagonal and is itself binary, all later entries must remain binary. This is an exact stopping rule. With allowed edits ±2, parity of the whole tape never changes, so when a previous diagonal has been recomputed for the alternate penultimate gap, its deeper binary tail uses the same Lucas submask register. The final-only scan below uses 237,630,953 comparison steps compared with roughly 1.46 billion for the nominal full-depth diagonals alone. I also checked the four final-only counts with a separate full-depth unpruned diagonal loop; the counts and zero failures agreed.

Run the two sections independently. `notify` may be an empty callback. Both use an exact odd sieve to make the fixture; actual magnitudes before the chosen two-gap suffix are part of the *restriction* on alternatives here, not a claim of a stronger coarsened-data certificate.

### Final-only scan

```js
function fast(){
const N=8388608,D=174,lim=148949000,M=new Uint8Array((lim>>1)+1),raw=new Uint8Array(N),Qs=[[3,5,7,11,13,61,809,5897],[3,5,7,11,17,61,809,5897],[3,5,11,13,61,809,2003,5897],[3,5,11,17,61,809,2003,5897]];
let ct=[0,0,0,0],fail=Array.from({length:4},()=>[]),fct=[0,0,0,0],last=0,h=-1,old=new Uint8Array(D+1),nw=old.slice(),j=0,pr=0,steps=0;
const ix=Array.from({length:D+1},(_,r)=>{let a=[];for(let i=r;;i=(i-1)&r){a.push(i);if(!i)return a}});
function calc(v,target){
 let nh=v>1?0:-1;if(target)target[0]=v;
 for(let r=1;r<=D&&r<=j;r++){if(r>h+1&&v<=1)break;let b=0;if(r-1<=h)b=old[r-1];else for(let z of ix[r-1])b^=raw[j-1-z]&1;
  v=Math.abs(v-b);steps++;if(target)target[r]=v;if(v>1)nh=r;
 }
 return nh;
}
for(let p=3;p<lim;p+=2)if(!M[p>>1]){if(p*p<lim)for(let x=p*p;x<lim;x+=2*p)M[x>>1]=1;
 if(pr){let x=(p-pr)/2, d=x<3?0:((Math.floor((x-3)/2)&1)?-2:2);raw[j]=x;
 if(d&&j>=D){let ids=[],a=p+2*d;for(let i=0;i<4;i++)if(Qs[i].every(q=>a===q||a%q)){ct[i]++;ids.push(i);}
 if(ids.length&&calc(x+d,null)===D)for(let i of ids){fct[i]++;if(fail[i].length<10)fail[i].push([j,p,a,pr,x,x+d,j-D]);}}
 h=calc(x,nw);[nw,old]=[old,nw];if(++j===N){last=p;break;}if((j&1048575)===0){}
 }
 pr=p;
}
if(j!==N)throw Error("N");return {ct,fct,fail,last,steps};
}
{const notify=()=>{};const a=fast();if(a.ct.join()!=="1889148,1948594,2287317,2357668"||a.fct.some(Boolean)||a.last!==148948157)throw Error(JSON.stringify(a));}
```

### Scan with a changed penultimate gap

```js
function fast(){
const N=8388608,D=174,lim=148949000,M=new Uint8Array((lim>>1)+1),raw=new Uint8Array(N),Qs=[[3,5,7,11,13,61,809,5897],[3,5,7,11,17,61,809,5897],[3,5,11,13,61,809,2003,5897],[3,5,11,17,61,809,2003,5897]];
let ct=[0,0,0,0],fail=Array.from({length:4},()=>[]),fct=[0,0,0,0],last=0,h=-1,old=new Uint8Array(D+1),nw=old.slice(),ah=-1,ao=old.slice(),an=old.slice(),am=0,dm=0,j=0,pr=0,steps=0;
const ix=Array.from({length:D+1},(_,r)=>{let a=[];for(let i=r;;i=(i-1)&r){a.push(i);if(!i)return a}});
function calc(v,target,prev=old,ph=h){
 let nh=v>1?0:-1;if(target)target[0]=v;
 for(let r=1;r<=D&&r<=j;r++){if(r>ph+1&&v<=1)break;let b=0;if(r-1<=ph)b=prev[r-1];else for(let z of ix[r-1])b^=raw[j-1-z]&1;
  v=Math.abs(v-b);steps++;if(target)target[r]=v;if(v>1)nh=r;
 }
 return nh;
}
for(let p=3;p<lim;p+=2)if(!M[p>>1]){if(p*p<lim)for(let x=p*p;x<lim;x+=2*p)M[x>>1]=1;
 if(pr){let x=(p-pr)/2, d=x<3?0:((Math.floor((x-3)/2)&1)?-2:2);raw[j]=x;

 if(am&&j>=D)for(let dd of d?[0,d]:[0]){let v=p+2*(dm+dd),ids=[];
 for(let i=0;i<4;i++)if((am>>i&1)&&Qs[i].every(q=>v===q||v%q)){ct[i]++;ids.push(i);}
 if(ids.length&&calc(x+dd,null,ao,ah)===D)for(let i of ids){fct[i]++;if(fail[i].length<10)fail[i].push([j,p,v,pr,x,x+dd,j-D,dm,raw[j-1]]);}
 }
 am=0;dm=d;if(d){let v=p+2*d;for(let i=0;i<4;i++)if(Qs[i].every(q=>v===q||v%q))am|=1<<i;}
 if(am){ah=calc(x+d,an);[ao,an]=[an,ao];}
 h=calc(x,nw);[nw,old]=[old,nw];if(++j===N){last=p;break;}if((j&1048575)===0){}
 }
 pr=p;
}
if(j!==N)throw Error("N");return {ct,fct,fail,last,steps};
}
{const notify=()=>{};const a=fast();if(a.ct.join()!=="1270315,1334392,1751219,1837559"||a.fct.some(Boolean)||a.last!==148948157)throw Error(JSON.stringify(a));}
```

The check does not imply that faults or alternative histories stop at length two. The unresolved replacement-panel question is whether older branching can combine with a suffix that passes in isolation.
