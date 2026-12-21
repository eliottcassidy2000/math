# Physical gap caps: actual windows versus the wheel ceilings

The physical gap-eight and gap-ten global ceilings are [41 and 75 sites](https://github.com/eliottcassidy2000/abstract-structures/blob/3d9c115f48a207591f61bb9d6ae4f29578b550a6/concepts/marked-path-jet-comparison/gilbreath-physical-half-gap-4-5-global-ceilings.md). For a nonzero literal binary third row both caps give the [wheel ceiling of 39 sites](https://github.com/eliottcassidy2000/abstract-structures/blob/a13f7cdf9e767e1f56afd711c73d6477057df7c9/concepts/marked-path-jet-comparison/gilbreath-physical-cap-8-10-binary-third-row-39.md). Those are distinct from the following finite **actual consecutive-prime** records.

Column entries are lengths in prime sites and the first witnessing interval. The first three report raw cap records with last prime ≤10^9. The last three also require the physical third half-offset row to consist of 0 and 1 and contain a 1, and have last prime ≤150,000,000. Start bounds are strict.

| Full gap cap | Raw >10³ | Raw >10⁶ | Raw >10⁸ | Binary >10³ | Binary >10⁶ | Binary >10⁸ |
|---|---|---|---|---|---|---|
| 8 | 14 (2657–2719) | 13 (86966771–86966833) | 13 (172039573–172039633) | 14 (2657–2719) | 13 (86966771–86966833) | 12 (105238691–105238753) |
| 10 | 20 (2647–2753) | 17 (925594429–925594513) | 17 (925594429–925594513) | 15 (2657–2729) | 13 (4057631–4057699) | 13 (105238681–105238753) |
| 12 | 27 (1423–1583) | 22 (124155719–124155893) | 22 (124155719–124155893) | 15 (2657–2729) | 15 (105238657–105238753) | 15 (105238657–105238753) |
| 14 | 38 (1399–1637) | 24 (1110913–1111091) | 24 (124155719–124155917) | 17 (37108483–37108633) | 17 (37108483–37108633) | 16 (105238643–105238753) |

In particular the raw cap-eight and cap-ten records above one million are 13 and 17 sites, versus 13 for both in the separate binary scan. The finite ceilings do not imply a bound outside the scanned heights. Near the origin the raw results are different: cap 8 and 10 both attain 30 sites from 2–113, cap 12 attains 38 sites from 541–773, and cap 14 attains 99 sites from 2–523. We report the binary scan only for odd-prime starts above the stated lower bounds. Starting at 2 can introduce a half-integer in an array expressed in half-offset units; it should not be accepted as a binary height.

## Exact replay

A segmented odd sieve enumerates all primes through each given ceiling (50,847,534 and 8,444,396 primes including 2). The raw scan keeps each longest suffix since the last large gap. For the binary scan the newest third-row cell uses the newest three half-gaps: it is | |g₂−g₁|−|g₁−g₀| |. If it is not 0 or 1, move the left endpoint just past that cell's first supporting prime. The longest such suffix has a nonzero read iff at least one surviving cell is 1. Thus the stream never loses a longer eligible window ending at the same prime. The listed witness intervals were also independently trial-divided.

```js
const raw=(N)=>{const B=1<<21,ps=[],Z=new Uint8Array(Math.floor(Math.sqrt(N))+1);for(let p=3;p<Z.length;p+=2)if(!Z[p]){ps.push(p);if(p*p<Z.length)for(let z=p*p;z<Z.length;z+=2*p)Z[z]=1;}
const caps=[8,10,12,14],cuts=[0,1000,1000000,100000000],M=caps.map(c=>cuts.map(h=>({len:0,count:0})));let prev=2,total=1,run=caps.map(c=>cuts.map(h=>[h<2?1:0,2]));
for(let L=3;L<=N;L+=2*B){const C=Math.min(B,Math.floor((N-L)/2)+1),S=new Uint8Array(C);for(const p of ps){if(p*p>L+2*C-2)break;let z=Math.max(p*p,Math.ceil(L/p)*p);if(!(z&1))z+=p;for(let j=(z-L)/2;j<C;j+=p)S[j]=1;}for(let j=0;j<C;j++)if(!S[j]){const p=L+2*j;total++;let gap=p-prev;
 for(let k=0;k<caps.length;k++)for(let h=0;h<cuts.length;h++){if(p<=cuts[h])continue;const l=run[k][h];if(gap>caps[k]||!l[0]){l[0]=1;l[1]=p}else l[0]++;
 const a=M[k][h];if(l[0]>a.len){a.len=l[0];a.count=1;a.first=l[1];a.end=p;}else if(l[0]===a.len){a.count++;}}
 prev=p;}}
return {N,caps,cuts,total,M};};
const binary=(N)=>{let P=2,n=1,gi=0,gj=0;const C=[8,10,12,14],H=[0,1000,1e6,1e8],A=C.map(()=>H.map(()=>[0,0,0,0])),M=C.map(()=>H.map(()=>[0,0,0])),Z=C.map(()=>H.map(()=>[0,0,0]));const ring=new Int32Array(64);ring[1]=2;
function on(q){const g=(q-P)/2;P=q;n++;ring[n&63]=q;const d=Math.abs(Math.abs(g-gj)-Math.abs(gj-gi));gi=gj;gj=g;
for(let c=0;c<4;c++)for(let h=0;h<4;h++){if(q<=H[h])continue;const t=A[c][h];
 let [s,a,b,v]=t;if(s===0&&H[h]===0&&n===2){s=1;a=2;b=1}
 if(!s||2*g>C[c]){s=n;a=q;b=n;v=0;}
 if(n>=b+3){if(d!==0&&d!==1)b=n-2;else if(d===1)v=n;}
 let l=n-s+1,B=M[c][h];if(l>B[0]){B[0]=l;B[1]=a;B[2]=q;}
 if(v>=b+3&&n-b+1>Z[c][h][0]){const e=Z[c][h];e[0]=n-b+1;e[1]=ring[b&63];e[2]=q;}
 t[0]=s;t[1]=a;t[2]=b;t[3]=v;
 }}
const B=1<<20, ps=[],z=new Uint8Array(Math.floor(Math.sqrt(N))+1);for(let p=3;p<z.length;p+=2)if(!z[p]){ps.push(p);if(p*p<z.length)for(let x=p*p;x<z.length;x+=2*p)z[x]=1;}
for(let L=3;L<=N;L+=2*B){const m=Math.min(B,Math.floor((N-L)/2)+1),S=new Uint8Array(m);for(const p of ps){if(p*p>L+2*m-2)break;let l=Math.max(p*p,Math.ceil(L/p)*p);if(!(l&1))l+=p;for(let k=(l-L)/2;k<m;k+=p)S[k]=1;}for(let k=0;k<m;k++)if(!S[k])on(L+2*k);}
return {N,n,C,H,M,Z}
};
console.log(raw(1000000000));
console.log(binary(150000000).Z.map(row=>row.slice(1)));
```

No record in this note proves attainment of an all-wheel ceiling or controls the leading Gilbreath wall.
