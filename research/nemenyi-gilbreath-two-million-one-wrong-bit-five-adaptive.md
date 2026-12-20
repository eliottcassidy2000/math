# Five adaptive interval attempts are sharp for one wrong bit at row 161

In the same final-prefix two-million-gap fixture as the [six fixed interval bits](https://github.com/eliottcassidy2000/math/blob/65226cf7bf95bf50d9f6159f122728077191027a/research/nemenyi-gilbreath-two-million-noisy-interval-feedback.md), feedback reduces the sharp worst-case budget to **five** when one report can be silently wrong. There are no interval rereads, extra prime tests, exact gap reads, or direct endpoint reads. This distinguishes the actual certified binary row from a bad row, not arbitrary pairs of nonactual rows.

Use cuts (A,E,E′,C,B) = (1094424,1319933,1319935,1319943,1319945). On a queried pair ask whether the interval sum equals its true residue mod 3, namely 0 when both cuts are of the same type (first three versus last two) and 1 otherwise. A truthful answer disagrees exactly when the two displacement residues differ. Allowed nonzero displacements of the first type are all −2, of the second type all +2.

## Upper bound

Fixing A,C,B and either E or E′ forces the true row, by the [endpoint-extended replay](https://github.com/eliottcassidy2000/math/blob/65226cf7bf95bf50d9f6159f122728077191027a/research/nemenyi-gilbreath-two-million-noisy-interval-feedback.md). Hence every bad row lies in the conservative five-cut model: all binary choices of whether each cut is displaced, except those with A,C,B zero and at least one of E,E′ also zero. There are 29 surviving displacement configurations, giving 23 distinct full interval transcripts. A yes (resp. no) follows the second (resp. third) entry in the following decision tree; vertices are numbered 0 to 4 in the stated order:
```js
const tree=[[0,3],[[0,4],[[1,3],[[1,4],"accept",[[2,4],"accept","reject"]],[[0,1],[[2,3],"accept","reject"],"reject"]],[[0,1],[[1,4],[[2,4],"accept","reject"],"reject"],"reject"]],[[0,1],[[0,4],[[1,3],[[2,3],"accept","reject"],"reject"],"reject"],"reject"]];
```
It distinguishes the honest all-yes transcript, with up to one lie, from any of the 23 bad transcripts with up to one lie. A branch saying reject does not assert that the true tape is prime-incompatible; it declines to certify the observed seed.

A short verification enumerates both the truthful and optional flipped branch at each node:
```js
let edges=[]; for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)edges.push([i,j]);
let bad=[];
for(let s=1;s<32;s++){
 if(!(s&25)&&(!(s&2)||!(s&4)))continue;
 let color=Array.from({length:5},(_,j)=>s>>j&1?(j<3?1:2):0);
 bad.push(edges.reduce((m,[i,j],p)=>m|((color[i]!==color[j])<<p),0));
}
function verify(t,w,left,used=0){
 if(typeof t==="string"){
  if(t!==(w?"reject":"accept"))throw Error("bad terminal");
  return;
 }
 let p=edges.findIndex(e=>e.join()===t[0].join()),b=w>>p&1;
 if(used>>p&1)throw Error("repeat");
 verify(t[1+b],w,left,used|1<<p);
 if(left)verify(t[2-b],w,left-1,used|1<<p);
}
for(let w of [0,...bad])verify(tree,w,1);
```

## Lower bound, even with exact sums

Use the four pure bad pair witnesses whose affected cut ranges are disjoint: {1094424}, [1319933,1319935], {1319943}, {1319945}. On the actual all-honest path, each witness must be distinguished by at least two queries, or it could imitate that path with one lie. A query distinguishes at most two witnesses, so four queries would have to distinguish exactly two each, and each witness would need to be distinguished exactly twice. Take a witness distinguished by the fourth query. Its other distinguishing query is among the first three. Let the first three answers be the actual values, then let the fourth be the bad witness's value. This transcript can come from the actual tape with its lie on the fourth query, or from the bad tape with its lie on the earlier distinguishing query. The fourth query cannot be the last. This argument also applies to any stronger exact-interval-sum protocol, because the ambiguity uses the exact alternative answer.

The result is a finite certificate, not a bound on prime adjacency or on indefinite Gilbreath renewal.
