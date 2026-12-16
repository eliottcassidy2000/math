# Actual consecutive primes realize the entire width-eight zero-mixed alphabet

All **144** integer coefficient rows from the [frozen zero-mixed alphabet](https://github.com/eliottcassidy2000/math/blob/c4438fc96aca6a73c4ef092ac62f700fa595aa5f/research/heraclitus_gilbreath_zero_mixed_integer_row_exact_sign_price.md) occur on eight actual consecutive prime gaps with **no ties**. The exact first cutoff containing all of them is **11,199,701**. The last new row is
```
−1, −3, −1, 1 | 1, 3, 3, 1
```
from gaps (16,14,4,42,50,18,6,4), starting at 11,199,547. Here the sign convention is right parent minus left parent before the absolute value, and the positive-sum coefficient gauge is the same as in the frozen alphabet. Trial division through sqrt(11,199,701) across the full interval gives precisely these nine consecutive primes:
```
11199547 11199563 11199577 11199581 11199623 11199673 11199691 11199697 11199701
```

## The billion-range census

Among 50,847,525 windows on odd primes through 10^9, there are 3,817,182 strict windows and 620,356 strict zero-mixed references. Their counts of single ranks 0,1,2 are respectively **249,202; 286,189; 84,965**. The observed minimum number of minority signs by rank drops to **7,7,6** in this range, compared to **9,7,7** through 20 million. That smaller census also independently reproduces the [previous rank counts](https://github.com/eliottcassidy2000/math/blob/6467d6efe52a1fdbb11a7dbb3bc1a23afdc4041c/research/gilbreath-mixed-cancellation-real-strict-prime-windows.md).

The spectrum is very far from uniform: the rarest row, (−1,−3,−3,−1 | 1,3,3,1), occurs 176 times, whereas (1,1,−1,−1 | −1,−1,−1,−1) occurs 17,115 times. Although every row is realized, **none** attains its frozen minimum sign price through 10^9, even comparing up to global sign. For each row compare the least observed minority count with the smaller of the two frozen prices for the row and its negative. The 144 excess prices 1,2,3,4 occur with multiplicities **9,39,89,7**.

## First occurrence catalogue

Enumerate the twelve block types (A,A+B,B+C,C), first by A=−1,1, within that by B=−2,0,2, and then by C=−1,1. Each line below fixes the first block (1-based); the columns fix the second block in the same order. Entries are the last prime of the first occurrence. This names the full set of witness packets without taking any claim about early gaps from the sign-price lower bound.

```
1: 3355853 1484849 1047499 451277 3205261 2223031 4954771 4639081 3128533 2315371 2149703 10668311
2: 5425457 1971857 928453 97673 3570761 3845173 849587 461119 1762129 235889 307031 11199701
3: 605333 58367 267193 186419 127123 1616983 348739 603457 578299 46301 359987 4319339
4: 2162087 1200583 79063 813997 102451 740321 866683 88177 206153 58369 855619 512999
5: 682951 1492879 144427 121271 970061 1391561 1189121 1525607 987199 1952131 2424553 3183511
6: 2016199 2532109 452983 131009 1224599 410651 3204451 295567 222293 77489 1256579 3197449
7: 875117 710257 334513 142969 1334743 1004981 1995221 1290853 705713 2355047 1323877 2606179
8: 2838727 1192267 464767 45263 715537 346097 272887 779707 82939 321569 133979 1886693
9: 229703 281539 451301 131899 653761 1368989 1514551 1224577 127103 146521 1200349 2695733
10: 448703 1085353 269879 214771 223229 340559 427717 293399 38603 288077 73679 2246323
11: 7397483 506101 388673 484733 782861 899153 4226333 352327 225457 365747 4811101 1837393
12: 1300931 3288151 795097 274451 390703 1334747 1281677 2887333 1472077 640369 1042357 1346881
```

## Replay

Use the [width-eight zero-mixed sign test](https://github.com/eliottcassidy2000/math/blob/6467d6efe52a1fdbb11a7dbb3bc1a23afdc4041c/research/gilbreath-mixed-cancellation-real-strict-prime-windows.md). After it passes, propagate signed coefficients backward from the apex, summing the two neighboring adjacencies at each step in the positive-sum gauge. The row key uses base seven digits c_i+3. The segmented sieve keeps the eight previous gaps across segment boundaries.

```js
const run=MAX=>{
const K=Math.floor(Math.sqrt(MAX)),T=1<<20,V=new Uint8Array(K+1),pr=[];
for(let p=2;p<=K;p++)if(!V[p]){if(p>2)pr.push(p);for(let k=p*p;k<=K;k+=p)V[k]=1;}
const gap=new Int32Array(16),row=new Int32Array(8),s=new Int8Array(28),d=new Int16Array(8),at=[0,0,7,13,18,22,25,27];
let prev=0,pos=0,np=0,windows=0,strict=0,z=0,firstAll=0;const ranks=[0,0,0],min=[99,99,99],R=new Map(),samples=[null,null,null];
function inspect(end){for(let i=0;i<8;i++)row[i]=gap[pos+i];let neg=0,kk=0;
for(let len=7;len>=1;len--)for(let k=0;k<len;k++){const c=row[k+1]-row[k];if(c===0)return;const b=c<0?-1:1;s[kk++]=b;if(b<0)neg++;row[k]=Math.abs(c);}
strict++;if(s[25]===s[26])return;const l=s[25]*s[22],r=s[26]*s[24],b=l*s[18];if(l*s[19]!==-b||r*s[20]!==b||r*s[21]!==-b)return;
z++;const rk=+(s[7]===s[8])+(s[11]===s[12]);ranks[rk]++;const m=Math.min(neg,28-neg);if(m<min[rk]){min[rk]=m;samples[rk]=[end,...gap.slice(pos,pos+8)];}
d[0]=s[27];for(let n=1;n<=6;n++){const o=at[7-n];for(let i=n;i>=0;i--)d[i]=s[o+i]*((i<n?d[i]:0)+(i>0?d[i-1]:0));}
let key=0;for(let i=0;i<8;i++)key=key*7+3+(i<7?d[i]:0)+(i>0?d[i-1]:0);
let v=R.get(key);if(!v){R.set(key,[1,end,rk,m]);if(R.size===144)firstAll=end;}else{v[0]++;if(m<v[3])v[3]=m;}
}
for(let lo=3;lo<=MAX;lo+=2*T){const hi=Math.min(MAX,lo+2*(T-1)),C=new Uint8Array(1+((hi-lo)>>1));
 for(const p of pr){if(p*p>hi)break;let q=Math.max(p*p,Math.ceil(lo/p)*p);if(!(q&1))q+=p;for(let k=(q-lo)>>1;k<C.length;k+=p)C[k]=1;}
 for(let k=0;k<C.length;k++)if(!C[k]){const p=lo+2*k;np++;if(prev){gap[pos]=gap[pos+8]=p-prev;pos=(pos+1)&7;if(np>=9){windows++;inspect(p)}}prev=p}
}
return {MAX,np,windows,strict,z,ranks,min,samples,firstAll,R:[...R]};
};
function decode(k){const a=Array(8);for(let j=7;j>=0;j--){a[j]=k%7-3;k=Math.floor(k/7);}return a;}
function cost(w){
 const E=(A,B,C,s)=>B?[0,1,2,1][+(A!==s)+ +(C!==s)+ +(Math.sign(B)!==s)]
                     :1+ +(A===C);
 const a=[w[0],w[1]-w[0],w[3]], b=[w[4],w[5]-w[4],w[7]];
 return 3+Math.min(E(...a,1)+E(...b,-1),E(...a,-1)+E(...b,1));
}
const f=run(1e9), excess={};
for(const [k,[n,p,r,m]] of f.R){
 const w=decode(k),e=m-Math.min(cost(w),cost(w.map(x=>-x)));
 excess[e]=(excess[e]||0)+1;
}
console.log({firstAll:f.firstAll,whollyStrict:f.strict,ranks:f.ranks,
             minorityMinimum:f.min,excess,rows:f.R.length});
```

These are actual strict consecutive-prime **references**. They do not realize arbitrary sign edits using primes, or settle the wall anchored at 2.
