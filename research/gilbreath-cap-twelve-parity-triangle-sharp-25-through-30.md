# Parity augmentation is sharp through distance 30, with two different thresholds

Extend [the eight-support optimum through distance 24](https://github.com/eliottcassidy2000/math/blob/7b1f33898d5a5343819bea933b2f8fb5a87a2270/research/gilbreath-cap-twelve-sharp-parity-augmentation.md) and [Euler's fan-in obstruction at 29](https://github.com/eliottcassidy2000/math/blob/cce454d32369ac4dba08b981c25ae17aa94952e3/research/euler-cap-twelve-parity-budget-breaks-at-distance29.md). Keep the 165 original source reports of the 32 extremal cap-twelve shapes. Extra parity reports are separately supplied true-source parities; repeated Boolean functions on different physical channels are allowed and separately charged.

| Target distance | Minimum extra reports | Minimum total fan-in | Maximum fan-in attained at both minima |
|---:|---:|---:|---:|
| 25 | 23 | 148 | 7 |
| 26 | 24 | 156 | 7 |
| 27 | 26 | 164 | 7 |
| 28 | 27 | 172 | 7 |
| 29 | 29 | 182 | 7 |
| 30 | 30 | 190 | 7 |

The **report** bound first changes at distance 25, whereas **fan-in** first changes at 29. In this range the two minimum formulas are, respectively,

    ceil((3D−30)/2)
    B(D)+2 max(0,ceil((D−28)/2)),

where B(D) is the original eight-disjoint-support lower bound. The maximum fan-in entries are sharp when the number of reports is itself minimal: averaging the certified total lower bound forces at least seven. They are not claims about the maximum fan-in at an unlimited number of reports.

## Triangle obstruction for report count

Let U={30,31,32} and V={15,16,…,26}. All three supports U, V and U∪V occur as source pair differences, of lengths 3,12,15. Their indicators satisfy an exact XOR relation. On every additional parity report, the three distinction bits therefore sum, as integers, to either zero or two. For distance D≥15 the total number of distinctions demanded across the three is at least (D−3)+(D−12)+(D−15)=3D−30. Hence at least ceil((3D−30)/2) extra reports are required. This needs the actual three supports and their relation, not just a list of short distances.

The incidence lower bound uses the eight disjoint supports for its base term and Euler's two disjoint outside-overlap certificates for the extra charge from distance 29. These lower bounds apply to every number of extra checks. The certificates below attain both lower bounds simultaneously.

## Replay

Use A from the certified wheel replay. Each inner array is one extra physical report. The replay exhausts all 496 unordered shape pairs. Cross-phase pairs are automatically separated because the maximum raw same-phase distance is 93, so complementary-pair distances are at least 72 before any extra reports.

~~~js
const W=[...A.values()], P=W.flatMap((u,i)=>W.slice(0,i).map(v=>u.flatMap((b,j)=>((b^v[j])>>1)&1?[j]:[])));
const G=[[30,31,32],[132,133,134],[6,8,11,12],[152,153,156,158],[57,58,60,62,65,95,96],[68,69,99,102,104,106,107],[15,16,17,18,19,20,21,22,23,24,25,26],[138,139,140,141,142,143,144,145,146,147,148,149]], seen=new Set(P.map(s=>s.join()));
const [U,V]=[G[0],G[6]];
const Q=[
 [35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96],
 [35,36,38,39,40,42,43,45,48,49,50,52,53,54,56,57,59,61,64],
 [68,69,110,111,112,114,115,116,119,121,122,124,125,126,128,129],
 [100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]
];
if(W.length!==32||!G.concat(Q,[[...U,...V].sort((a,b)=>a-b)]).every(s=>seen.has(s.join()))||
 new Set(G.flat()).size!==G.flat().length||Math.max(...P.map(s=>s.length))!==93)
 throw Error("source support checks");
const cert={
 25:[[32,15,6,96,132,152,107],[32,15,6,57,132,152,69],[32,15,6,95,132,152,69],[32,15,6,95,132,152,69],[32,15,6,95,139,152,99],[32,15,6,132,139,152,69],[32,15,6,132,139,152,107],[32,15,6,132,139,152,69],[32,15,6,132,139,152,99],[32,15,6,132,139,152,69],[32,15,95,132,139,152],[32,15,57,132,139,152],[32,6,95,132,139,152],[32,6,57,132,139,152],[32,6,62,132,139,152],[32,6,96,132,139,69],[32,6,95,132,139,107],[32,6,57,132,152,68],[32,6,65,132,152,107],[32,6,95,132,152,107],[32,6,57,132,152,69],[32,6,95,132,152,107],[15,6,57,132,152,107]],
 26:[[32,15,6,57,132,152,107],[32,15,6,57,132,152,69],[32,15,6,95,132,152,69],[32,15,6,57,132,152,107],[32,15,6,57,132,152,69],[32,15,6,57,139,152,69],[32,15,6,132,139,152,107],[32,15,6,132,139,152,107],[32,15,6,132,139,152,69],[32,15,6,132,139,152,106],[32,15,6,132,139,152,69],[32,15,95,132,139,152,106],[32,15,95,132,139,152],[32,6,95,132,139,152],[32,6,95,132,139,152],[32,6,95,132,139,152],[32,6,95,132,139,152],[32,6,57,132,139,68],[32,6,57,132,139,69],[32,6,95,132,152,107],[32,6,95,132,152,107],[32,6,60,132,152,69],[32,6,57,132,152,107],[15,6,95,132,152,69]],
 27:[[32,18,11,95,133,152,69],[32,15,11,60,134,152,107],[32,25,12,57,148,152,107],[32,18,12,95,141,152,69],[30,21,11,132,148,152,107],[30,16,11,132,144,152,69],[31,17,11,132,148,153,69],[30,21,11,132,139,158,107],[30,25,8,132,140,156],[32,24,12,132,146,153],[32,23,57,132,139,152],[32,15,57,132,149,156],[31,21,57,134,142,156],[32,12,57,132,143,152],[30,11,95,133,149,107],[31,8,95,134,143,69],[31,6,95,132,141,107],[32,6,95,133,153,69],[32,11,57,132,152,107],[31,11,95,133,156,69],[30,8,95,132,153,69],[30,8,95,132,158,107],[30,6,57,133,153,69],[31,12,95,134,156,69],[24,6,57,133,156,99],[21,6,95,132,152,69]],
 28:[[32,15,6,95,132,156,107],[30,15,6,95,132,152,107],[32,20,11,95,134,156,107],[32,15,11,57,141,152,107],[32,18,12,95,139,152,107],[32,19,6,132,142,152,69],[32,15,8,132,139,152,69],[32,15,6,132,143,158,107],[32,15,6,132,149,152,69],[30,23,6,132,142,152,69],[32,15,12,132,145,153],[32,15,95,132,139,152],[32,16,57,132,138,152],[32,19,57,132,147,152],[30,6,95,132,139,156],[32,6,95,133,143,152],[32,11,57,132,148,107],[30,12,95,132,139,69],[32,12,96,132,139,68],[32,11,57,132,156,107],[32,6,95,132,156,69],[32,8,57,134,152,69],[32,11,57,132,152,107],[32,12,57,133,152,69],[30,6,95,133,152,69],[15,6,57,132,152,69],[23,12,95,132,156,69]],
 29:[[32,15,6,57,139,152,69],[32,15,6,95,139,152,107],[32,15,6,95,139,152,107],[32,15,6,132,139,152,69],[32,15,6,132,139,152,107],[32,15,6,132,139,152,69],[32,15,6,132,139,152,43],[32,15,6,132,139,152],[32,15,6,132,139,152],[32,15,6,132,139,152],[32,15,57,132,139,152,128],[32,15,57,132,139,152],[32,15,95,132,139,152],[32,15,57,132,139,69],[32,6,95,132,139,107],[32,6,57,132,139,107],[32,6,95,132,139,69],[32,6,95,132,152,69],[32,6,95,132,152,69],[32,6,57,132,152,107],[32,6,57,132,152,107],[32,6,95,132,152,107],[32,6,57,132,152,69],[32,6,95,132,152,69],[32,6,95,132,152,69],[32,6,95,132,152,69],[15,6,57,132,152,107],[15,6,57,132,152,69],[15,6,95,132,152,107]],
 30:[[32,15,6,95,132,152,69],[32,15,6,57,139,152,107],[32,15,6,57,139,152,107],[32,15,6,95,139,152,69],[32,15,6,132,139,152,107],[32,15,6,132,139,152,69],[32,15,6,132,139,152,107],[32,15,6,132,139,152,69],[32,15,6,132,139,152],[32,15,6,132,139,152,125],[32,15,6,132,139,152,49],[32,15,95,132,139,152],[32,15,95,132,139,152],[32,15,57,132,139,152],[32,15,57,132,139,152],[32,6,95,132,139,69],[32,6,95,132,139,107],[32,6,95,132,139,69],[32,6,57,132,139,69],[32,6,95,132,152,69],[32,6,95,132,152,69],[32,6,95,132,152,69],[32,6,57,132,152,107],[32,6,95,132,152,69],[32,6,57,132,152,107],[32,6,57,132,152,107],[32,6,57,132,152,107],[15,6,57,132,152,69],[15,6,95,132,152,107],[15,6,95,132,152,69]]
};
for(const [key,B] of Object.entries(cert)){
 const d=+key,r=Math.ceil((3*d-30)/2);
 const z=G.reduce((a,g)=>a+d-g.length,0)+2*Math.max(0,Math.ceil((d-28)/2));
 const dist=P.map(s=>s.length+B.reduce((t,p)=>t+p.reduce((b,j)=>b^Number(s.includes(j)),0),0));
 if(B.length!==r||B.flat().length!==z||B.some(p=>p.length>7||new Set(p).size!==p.length)||
    Math.min(...dist)!==d)
   throw Error("failed parity certificate at "+d);
}
~~~

These are supplementary measurements on a finite template family, not a theorem about forming actual longest prime windows or about the Rule 30 center column.
