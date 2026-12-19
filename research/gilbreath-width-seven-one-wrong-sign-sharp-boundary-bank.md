# Sharp width-seven reading budget with one wrong sign

Extend the [exact-span audit](./gilbreath-span-collisions-are-unit-endpoint-transfers.md). There are seven half-gaps in 1–7, at most two above 4. Trust top parity and physical span, but allow one arbitrary wrong ternary direction symbol (including a tie). The target is the first positive depth with left entry >1, or never. Fresh second bits are reliable.

**Exact span or span mod 7: one transcript-selected bit suffices, but a fixed bank needs exactly four.** One fixed bank has (depth, zero-based column) positions (0,0), (0,2), (0,6), (1,5). Both minima hold on actual consecutive primes above 17.

**Span mod 3: two transcript-selected bits suffice on the wheel.** The three-label wheel fiber also found in [this note](./gilbreath-width-seven-one-wrong-sign-three-labels.md) makes this sharp; the prime witnesses below now transfer sharpness to consecutive primes.

Enumerate the half-gap words and retain those whose eight prime offsets do not fill all residues mod 3, 5 or 7. Exactly 10,146 words remain. Within a parity/span bucket, two true ternary logs share a possible report iff their Hamming distance is at most two.

| Span register | Pair counts at sign distances 0,1,2 | Unlike-first-hit counts | Max words per reported transcript |
|---|---|---|---|
| exact or mod 7 | 2, 25, 955 | 0, 9, 76 | 4 |
| mod 3 | 13, 371, 1566 | 8, 49, 162 | 5 |

For each reported transcript the candidate words are its radius-one preimage. A set of fresh sites works exactly when it hits the second-bit XOR support of every pair with unlike first hits in that preimage. The code checks that one site always suffices for exact span or mod 7, even when four words remain. For mod 3, if there is no common site it finds a two-site hitting set. For a fixed bank, take the union of the constraints across all possible reported transcripts, equivalently impose the constraint for each unlike-label pair at sign distance at most two. The given four-site bank is verified against all such pairs.

The eleven actual-prime pairs in the replay below kill all 3,276 three-site banks. For example, starts 17,807,831 and 1,615,631 have equal span 42, but first go hot never versus depth one. Their sign logs differ at two sites; the adversary reports one symbol from each word. The second bit at depth one, column five, distinguishes them.

This is a finite translated-cone recovery result, not a result about the prime-2 wall.

## Exact prime lower certificates

Masks flatten the cone in row-major order with top-left the least significant bit. The code verifies every prime and composite across each consecutive-prime window.

```js
const certificate=[[12141937,25527611,193],[17807831,1615631,220336176],[8817287,13582727,24835],[275963,21992183,902],[11697431,1825661,2053704],[26555647,21557,112269345],[1604081,14950337,194185312],[26555647,2710921,112269404],[6057173,14759861,194185243],[61631,2645891,901],[1459,8654017,214458738]];
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
function read(p){if(!prime(p))throw Error('start');let w=[];for(let x=p;w.length<7;){let y=x+2;while(!prime(y))y+=2;w.push((y-x)/2);x=y;}
let a=w,s='',mask=0,k=0,h=null,r=0;while(a.length){if(r&&h===null&&a[0]>1)h=r;for(const z of a){if(z&2)mask|=1<<k;k++;}a=a.slice(1).map((z,i)=>z-a[i]);s+=a.map(z=>1+Math.sign(z)).join('');a=a.map(Math.abs);r++;}
return {w,s,h,mask};}
for(const [p,q,M] of certificate){const a=read(p),b=read(q);
if(a.w.some((x,i)=>x<1||x>7||b.w[i]<1||b.w[i]>7||(x-b.w[i])%2)||[a,b].some(z=>z.w.filter(x=>x>4).length>2)||a.w.reduce((s,x,i)=>s+x-b.w[i],0)!==0||a.h===b.h||[...a.s].filter((x,i)=>x!==b.s[i]).length>2||(a.mask^b.mask)!==M)throw Error('prime pair');}
for(let i=0;i<28;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)if(certificate.every(z=>z[2]&((1<<i)|(1<<j)|(1<<k))))throw Error('three-bit bank');
```

## Exhaustive wheel upper bounds

Inside the reader, h is the remaining row length of the first positive hot depth, or zero for never. This relabeling preserves equality of labels.

```js
function scan(n,mod=0){
const G=new Map(), A=[], W=[3,5,7,11,13,17].filter(p=>p<=n+1);
function walk(w,x,offset,large){if(w.length<n){for(let j=1;j<=7;j++)if(large+(j>4)<=2)walk([...w,j],x+2*j,[...offset,x+2*j],large+(j>4));return;}
if(!W.every(p=>new Set(offset.map(o=>o%p)).size<p))return;
let a=w,s='',mask=0,i=0,h=0,r=0;
while(a.length){if(r && !h&&a[0]>1)h=r;for(let z of a){if(z&2)mask|=1<<i;i++} a=a.slice(1).map((z,j)=>z-a[j]);s+=a.map(z=>1+Math.sign(z)).join("");a=a.map(Math.abs);r++}
let k=w.map(z=>z&1).join('')+':'+(mod?x%mod:x), I=A.length; A.push({w,s,mask,h,x});
if(!G.has(k))G.set(k,[]);G.get(k).push(I);
}
walk([],0,[0],0);
const R=new Map();let allDiff=new Set();let pair=[0,0,0],hot=[0,0,0],first=null,blind=[],biggest=0,worst=0,worstRecord=null;
for(let [k,list] of G){let balls=new Map();for(let i of list){let s=A[i].s;for(let j=-1;j<s.length;j++)for(let v of (j<0?['']:[...'012'].filter(v=>v!==s[j]))){let u=j<0?s:s.slice(0,j)+v+s.slice(j+1);if(!balls.has(u))balls.set(u,[]);balls.get(u).push(i);}}
for(let [bad,inds] of balls){biggest=Math.max(biggest,inds.length);if(inds.length<2)continue;let diff=[];for(let ii=0;ii<inds.length;ii++)for(let jj=0;jj<ii;jj++){let i=inds[ii],j=inds[jj],a=A[i],b=A[j];if(a.h===b.h)continue;diff.push(a.mask^b.mask);allDiff.add(a.mask^b.mask);if(a.mask===b.mask)blind.push([a,b,bad]);}if(!diff.length)continue;let K=-1;for(let i=0;i<n*(n+1)/2;i++)if(diff.every(d=>d&(1<<i))){K=i;break;}if(K<0){let choice=[];for(let i=0;i<28;i++)for(let j=0;j<i;j++)if(diff.every(d=>d&((1<<i)|(1<<j))))choice.push([j,i]);if(worst<(choice.length?2:3)){worst=choice.length?2:3;worstRecord={bad,k,inds:inds.map(i=>A[i]),choice};}}else worst=Math.max(worst,1);
}
for(let ii=0;ii<list.length;ii++)for(let jj=0;jj<ii;jj++){let a=A[list[ii]],b=A[list[jj]],d=0;for(let i=0;i<a.s.length&&d<=2;i++)d+=a.s[i]!==b.s[i];if(d>2)continue;pair[d]++;if(a.h!==b.h){hot[d]++;if(d>0&&!first)first=[a,b];}}
}let bank=null;function go(left,selection,min){if(![...allDiff].some(d=>!(d&selection))){bank=Array.from({length:28},(_,i)=>i).filter(i=>selection&(1<<i));return true;}if(!left)return false;for(let i=min;i<28;i++)if(go(left-1,selection|(1<<i),i+1))return true;return false;}for(let j=0;j<=6&&!bank;j++)go(j,0,0);return {bank,distinctDiff:allDiff.size,n,mod,words:A.length,pair,hot,biggest,worst,worstRecord,blind:blind.slice(0,3),blindCount:blind.length,first};
}
for(const [m,want,max,minimum] of [[0,[0,9,76],4,1],[3,[8,49,162],5,2],[7,[0,9,76],4,1]]){
const x=scan(7,m);
if(x.words!==10146||String(x.hot)!==String(want)||x.biggest!==max||x.worst!==minimum||x.blindCount)throw Error('census');
if(m!==3&&String(x.bank)!=='0,2,6,12')throw Error('bank');
}
```

### Actual-prime update for the trit

The three words are all consecutive-prime windows: starts 54,115,483, 1,155,929, 21,957,961, respectively. This matches the wheel upper bound: the trit also needs exactly two selected bits on actual primes. See the [prime replay](https://github.com/eliottcassidy2000/math/blob/9f4144f6f61118937118434d7cd1e8b4d6297b1b/research/gilbreath-width-seven-wrong-sign-three-real-prime-labels.md).
