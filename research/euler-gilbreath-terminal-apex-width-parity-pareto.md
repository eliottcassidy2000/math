# The exact width–parity Pareto frontier below the 2,780-gap certificate

Assume the existing 2,780-terminal-gap certificate at the tape of N=4,692,519 half-gaps through 80,420,113, for the positive synthetic gap cap 8192. A shorter appended width inherits binarity of all its columns by truncation (the one-sided difference dependency never uses a later appended column). Hence the normalized apex at width m is a genuinely binary output. Its linear parity expression depends on exactly those appended indices whose global zero-based source label is a submask of d=N+m−1.

On each width m, **each such appended parity is necessary** in the deterministic worst case if only individually named, raw parity reads are allowed: holding all other appends fixed, that bit can be changed using positive half-gaps 1 and 2 within the cap, and the output flips. Thus the number of submasks lying in [N,d] is precisely the query cost, not just an upper bound. This is a different model from independent pooled XOR, where a single suitable parity query could read the aggregate.

Maximizing width while minimizing raw parity reads gives exactly these four nondominated pairs:
```
width    required parity bits
1498     1
2522     2
2778     4
2780     8
```
In particular truncating only the last **two** appends halves the parity budget from eight to four. The original prime-2 wall has zero appended reads at all these widths; this tradeoff is for the *normalized* apex.

## Exact short enumeration
```js
const N=4692519,nmax=2780,P=[];
for(let m=1;m<=nmax;m++){
 const d=N+m-1;let c=0;
 for(let s=d;;s=(s-1)&d){if(s>=N)c++;if(!s)break;}
 P.push([m,c]);
}
const A=P.filter(([m,c])=>!P.some(([x,y])=>x>m&&y<=c));
if(JSON.stringify(A)!=="[[1498,1],[2522,2],[2778,4],[2780,8]]")throw Error("frontier");
```

The 2,510 uniform-layer control can similarly be trimmed based on this readout, but the displayed frontier uses the larger certified family. This is a finite consequence of the known cooling result, not an independent bound on how many appends can be cooled.

## Update: the independently verified 2,804-column certificate

Apply the same proof with nmax=2804 using the [153-layer exact replay](./gauss-gilbreath-2804-actual-terminal-quota-replay.md). The updated frontier is
```
1498:1, 2522:2, 2778:4, 2794:8, 2802:16, 2804:32.
```
The previous 2,780-width endpoint is dominated by 2,794 at the same eight-read budget. Dropping two of the newly certified 2,804 columns halves the apex cost; dropping ten quarters it. The original wall still requires zero appended reads. Certificate inheritance via one-sided truncation is independent of the scheduling mechanism.

## Update: the 2,809-column hybrid certificate

With [the suffix/restart hybrid replay](./gauss-gilbreath-2809-hybrid-suffix-quota-replay.md), the last four nondominated points become 2802:16, 2806:32, 2808:64, 2809:128. The first four through 2794:8 are unchanged. In particular one-column or three-column truncation saves respectively one half or three quarters of the largest certified normalized-apex parity budget. This uses the very same Lucas support scan, with nmax=2809.
