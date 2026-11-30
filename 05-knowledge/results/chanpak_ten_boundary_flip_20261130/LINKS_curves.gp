models = [[-3,4,-4],[0,4,16],[13,72,144]];
conductors = [112,448,21];
invariants = [432/7,432/7,47^3/63];
{for(i=1,3,
  v=models[i]; E=ellinit([0,v[1],0,v[2],v[3]]);
  if(ellglobalred(E)[1]!=conductors[i] || E.j!=invariants[i] || ellap(E,11)!=4,error("quotient ",i));
  print("conductor ",conductors[i],", j = ",E.j,", trace at 11 = 4");
)}
