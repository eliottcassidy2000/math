# Exact cross-anchor deletion staircase on Gilbreath row 155

With relaxed distances on only two opposite-anchor weak pairs, let n be the smaller of their two allowances. Every other pair still needs distance at least 3030, and the bank uses distinct balanced physical XORs. [Euclid](https://github.com/eliottcassidy2000/math/blob/8f76dbb82d94fbb954aa6bae219c7af81ded1611/research/euclid-gilbreath-row155-two-named-budget-saturation.md) attained 92 saved reads at n=92; [Euler](https://github.com/eliottcassidy2000/math/blob/3732758cd66667ef8b4ad861bcc6e07b2b66770f/research/euler-gilbreath-row155-cross-anchor-sharp-112.md) obtained the sharp plateau of 112. The complete law for the savings from 5982 is

~~~
0 ≤ n ≤ 92:      n
92 ≤ n ≤ 130:    46 + floor(n/2)
131 ≤ n ≤ 133:   111
134 ≤ n:         112.
~~~

Thus the last extra read cannot be saved at allowance 132 or 133, even though aggregate critical-pair capacity permits 132.

## Upper bound

Normalize the chosen weak labels to indices 0,3 in the six-budget ledger (symmetry permutes the two marked triples internally). A deletion has either zero weak signature or exactly those two weak bits. Write x for the number of the second kind, so x≤n. Of the 22 free masks, 21 hit both of a complementary pair of critical guards, each with 67 original spare units; the remaining one special mask hits neither. Let t be the number of the 21 deleted and b ∈ {0,1} indicate deletion of the special one. Then x+2t≤134. Hence total deletions x+t+b≤min(n+22,68+floor(n/2)).

For each of four middle labels A, the two comparisons with the anchors both have 67 original spare units. Every cross mask hits exactly one of those two comparisons. The special free mask hits both on each label; every other free mask hits both on at least one label. Therefore t=0,b=1 forces x≤132, and t≥1,b=1 forces x≤130. If t≥1,b=0, then x+t≤133 by the first guards. If t=0,b=0, then x≤134. These cases prove the sharper 133-deletion ceiling when n≤133 and 134 overall.

## Lower bound and packet ladder

The certificate starts from 134 same-signature masks with no free deletions. At layer r=2 remove four named masks and allow the special free deletion plus the first two ordinary free deletions; at each r=3,...,21 remove two more and add one ordinary free deletion. The r-th layer has 134−2r paid and r+1 free deletions. This reaches each even allowance from 92 to 130. Intermediate odd values use the preceding layer. The layer at n=92 uses all 22 free cuts and can discard any desired number of paid deletions to attain every smaller allowance. The 134-paid bank closes the last step.

The structure is an overlap of two distinct guard systems: the first measures the whole cross packet, while the second reads four separately marked pairs and kills the apparent last step. No inference to infinite prime renewal is made.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const W=[31169,31425,29633,16623,20718,18670,29126,26823,28871,17351,21446,25287,25031,22727,27078,30918,20935,29382,18887,25542,29160,25065,29416,23272,21480,26857,18921,30952,23016,25321,22761,17385,21225,28905,23242,25546,19402,21195,20939,27082,27338,29386,18891,25061,18917,25317,19428,26853,29156,25572,20965,22757,25548,28877,19149,25293,18893,21452,27340,27084,25037,29388,22755,29410,19426,20963,25570,25059,21219,29154,26851,30946,18883,25283,27074,21442,17347,21187,29378,19394,21229,18925,29164,21484,27116,28909,27372,20973,20933,19141,18885,22725,27332,29124,25285,27076,29380,23236,25323,23274,26859,19179,21482,19434,25578,17387,21227,29418,19400,22984,22729,29128,30920,20937,29384,27080,25033,25544,22759,21478,18919,17383,19430,28903,25319,29158,30950,20967,20686,17102,24782,31712,23521,31457], chain=[[[25037,19426],15149],[[20933,19179],15139],[[29633,20718],12591],[[21484,25283],12847],[[29388,29154],14638],[[30920,25319],6703],[[20965,27338],2863],[[27084,30946],11054],[[20937,22759],15145],[[25548,29410],15141],[[25065,18887],14894],[[25033,19430],14383],[[26853,25546],10799],[[28905,25031],10543],[[27076,21227],15143],[[22757,29386],6447],[[22729,20967],13102],[[19141,21482],9007],[[25293,25059],6958],[[29384,18919],15147],[[29380,25578],4911]];
const weak=[[8,6],[8,18],[8,19],[0,10],[0,13],[0,14]];
const p=x=>{let a=0;while(x){x&=x-1;a^=1;}return a;};
const B=Array.from({length:32768},(_,i)=>i).filter(m=>C.reduce((s,x)=>s+p(m&x),0)===10), inv=new Set(B);
const sig=m=>weak.reduce((s,[a,b],k)=>s|(p(m&(C[a]^C[b]))<<k),0),free=B.filter(m=>sig(m)===0),f=15119;
const P=C.flatMap((x,i)=>C.slice(0,i).map((y,j)=>[i,j,x^y])).filter(([i,j])=>!weak.some(([s,t])=>i===Math.max(s,t)&&j===Math.min(s,t)));
const test=(v,i,j)=>p(v&(C[i]^C[j]));
const n=(L,a,b)=>L.reduce((s,m)=>s+test(m,a,b),0);
const G=B.filter(m=>sig(m)===9), toxic=free.filter(m=>m!==f);
if(B.length!==6004||free.length!==22||toxic.some(m=>!([2,3,4,5].some(i=>test(m,0,i)))))throw Error("inventory");
for(const [a,b] of [[7,6],[7,18],[7,19],[7,10],[7,13],[7,14]]){
 if(n(B,a,b)!==3097||toxic.some(m=>!test(m,a,b))||test(f,a,b))throw Error("first guards");
}
if(G.some(m=>test(m,7,6)+test(m,7,18)!==1))throw Error("guard complement");
for(let i=2;i<=5;i++){
 if(n(B,0,i)!==3097||n(B,8,i)!==3097||G.some(m=>test(m,0,i)+test(m,8,i)!==1)||test(f,0,i)!==1||test(f,8,i)!==1||free.some(m=>test(m,0,i)!==test(m,8,i)))throw Error("second guards");
}
const check=(X,g,len)=>{const Z=[...X,...g];if(X.length!==len||new Set(Z).size!==Z.length||Z.some(m=>!inv.has(m))||X.some(m=>sig(m)!==9)||g.some(m=>sig(m)!==0))throw Error("bank");
 if(P.some(([i,j])=>n(B,i,j)-n(Z,i,j)<3030))throw Error("distance");};
check(W,[],134);
for(let r=2;r<=21;r++){const a=chain.slice(0,r),rem=new Set(a.flatMap(row=>row[0]));check(W.filter(m=>!rem.has(m)),[f,...a.map(row=>row[1])],134-2*r);}

```
