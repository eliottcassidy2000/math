// Cap-14 mode-2 exact tap and conflict graph replay. Run with Node.js.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}




const H=shapes()[59];let row=H.map(a=>a.slice(1).map((v,i)=>(v-a[i])/2&1)); const M=new Map(), byAddress=new Map();
for(let d=0;row[0].length;d++,row=row.map(x=>x.slice(1).map((v,i)=>v^x[i])))
 for(let j=0;j<row[0].length;j++){
 const m=row.reduce((s,r,i)=>s|(r[j]<<i),0);byAddress.set(d+":"+j,m);
 if(!M.has(m))M.set(m,[d,j]);
 }
const C=[...M.keys()], mask=new Uint8Array(1<<18),rep=new Map(C.map(x=>[x,[M.get(x)]]));
const must=x=>{if(!x)throw Error("certificate");};
for(const c of C)mask[c]=1;
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(!mask[C[i]^C[j]]){
 const x=C[i]^C[j];mask[x]=2;rep.set(x,[M.get(C[i]),M.get(C[j])]);
}
const m2=mask.slice();
for(let x=0;x<mask.length;x++)if(m2[x]===2)for(const c of C)if(!mask[x^c])mask[x^c]=3;
let cnt=[0,0,0,0];for(const x of mask)cnt[x]++;
must(cnt.join()==="0,1487,209246,51411");
let double=0;for(let i=0;i<1<<17;i++)if(mask[i]===3&&mask[262143^i]===3)double++;
must(double===11654&&mask[181]===3&&mask[262143^181]===3);
const m1=[[14,23],[37,12],[49,6],[27,11],[30,13]], mD2=[[44,2],[22,22],[34,3],[9,3],[45,7],[39,10]];
const X1=m1.map(x=>byAddress.get(x.join(":"))),X2=mD2.map(x=>byAddress.get(x.join(":")));
const A=[42924,134110,51514,145824,148153,206895,256872,47325,105012],B=[149152,60681,34675,23397,30168,182524,139343,250985,224849,193045,123844,82237],Q=[[513,214195,88931,123438,68511,111314,21245,201807,28251,207081,79673,160139,92101,122504,16039,227349],[202317,35557,148715,188352,116049,14034,63563,102862,173447,207683,77288,254600,25565,20238,46889,124518,86947,160100,97413],[237819,181791,162893,187112,235797,127558,44660,114307,177332,39979,218278,71806,19127,141511,232076,93336,53457,198241,143898,122925,248914,71389,227889],[116213,55948,188839,151375,62738,85930,255516,256722,44254,206343,231590,66974,82548,92482,49231,150737,140520,182144,107465,225740,158012,164730,11157,125993,231705,25275,44900],[39541,106713,80556,28766,59947,118919,84722,86857,117052,62352,27109,74519,149149,33742,6587,131104,170581,237817,211596,159870,190987,250023,46381,217961,248092,193456,158149,205623,18109,164846,137627],[243218,102344,251776,118293,187465,91112,92723,212513,137563,217690,58490,162209,44649,209516,173490,68563,143174,159554,149135,239755,129218,254277,62219,216234,214385,158364,14233,97560,183096,239900,230187,189137,170736,206041],[183593,183593,131571,131571,46475,46475,251089,251089,157418,157418,73082,73082,29529,29529,92345,92345,108464,108464,208705,208705,161076,161076,138904,138904,60498,60498,241768,241768,246554,246554,83404,83404,34429,34429,87587,87587,56288,56288],[233924,46861,106250,52807,183150,220712,231655,193225,240548,77645,138635,259394,149347,121894,86955,159137,46562,190082,165213,63781,96595,142222,201527,143974,248136,100257,208451,18823,39635,169007,21454,31980,74090,43578,187152,122895,115433,47969,73412,18292,225797,137321],[111114,234895,120391,70581,232766,55993,83547,219489,247833,63754,87514,187666,55216,185066,20271,105516,139208,169078,138856,151981,161300,230314,164699,233108,154375,248272,35686,212131,36801,122499,203462,258828,71803,83404,53494,131743,213154,19598,125676,102725,247329,71480,39069,84790,80786,219740],[198277,87301,213393,157060,154675,223832,209251,85786,14185,55477,136110,203324,15856,77014,236848,153258,7865,161908,142423,72118,11225,94435,19231,94828,45584,249325,210589,96053,228241,161748,159267,42807,64652,97546,1405,202074,139710,206893,20448,73414,20703,105285,185174,150372,138823,76710,137673,82675,30991,83068]];
const codes=[X1,X2,A.slice(0,-1),A,B.slice(1),B,...Q.flatMap(x=>[x.slice(1),x])];
function dMin(X){let m=X.length;for(let j=0;j<18;j++)for(let k=0;k<j;k++)m=Math.min(m,X.reduce((s,x)=>s+(((x>>j)^(x>>k))&1),0));return m;}
for(let i=0;i<codes.length;i++){
 const X=codes[i];must(dMin(X)===i+1);
 const P=X.map(x=>rep.get(x));must(P.every((p,j)=>p&&p.length<=2&&p.reduce((b,[d,h])=>b^byAddress.get(d+":"+h),0)===X[j]));
 if(typeof process!=="undefined"&&process.argv.includes("--taps"))console.log({d:i+1,n:X.length,P});
}
must(codes.map(x=>x.length).join()==="5,6,8,9,11,12,15,16,18,19,22,23,26,27,30,31,33,34,37,38,41,42,45,46,49,50");
console.log({arityCensus:cnt,needsThreeEvenUpToComplement:double,optimalLengths:codes.map(x=>x.length)});
