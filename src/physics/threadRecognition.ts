import * as THREE from 'three';

export type ThreadCandidate = {
  axis: 'x'|'y'|'z';
  axisDirection: {x:number;y:number;z:number};
  axisOrigin: {x:number;y:number;z:number};
  majorDiameter: number;
  minorDiameter: number;
  pitch: number;
  turns: number;
  confidence: number;
  handedness: 'right'|'left'|'unknown';
  gender: 'male'|'female'|'unknown';
  axialStart: number;
  axialEnd: number;
  evidence: string;
};

type Interval = {start:number;end:number;lag:number;correlation:number;score:number};

function principalAxis(points:THREE.Vector3[],center:THREE.Vector3,size:THREE.Vector3):THREE.Vector3 {
  const covariance=[[0,0,0],[0,0,0],[0,0,0]];
  for(const point of points){
    const d=point.clone().sub(center),v=[d.x,d.y,d.z];
    for(let i=0;i<3;i++)for(let j=i;j<3;j++)covariance[i][j]+=v[i]*v[j];
  }
  for(let i=0;i<3;i++)for(let j=i;j<3;j++)covariance[i][j]/=Math.max(points.length,1);
  covariance[1][0]=covariance[0][1];covariance[2][0]=covariance[0][2];covariance[2][1]=covariance[1][2];
  const order=[0,1,2].sort((a,b)=>size.getComponent(b)-size.getComponent(a));
  let axis=new THREE.Vector3().setComponent(order[0],1);
  for(let iteration=0;iteration<40;iteration++){
    const next=new THREE.Vector3(
      covariance[0][0]*axis.x+covariance[0][1]*axis.y+covariance[0][2]*axis.z,
      covariance[1][0]*axis.x+covariance[1][1]*axis.y+covariance[1][2]*axis.z,
      covariance[2][0]*axis.x+covariance[2][1]*axis.y+covariance[2][2]*axis.z,
    );
    if(next.lengthSq()<1e-24)break;
    next.normalize();
    if(next.dot(axis)<0)next.negate();
    if(next.distanceToSquared(axis)<1e-18){axis.copy(next);break;}
    axis.copy(next);
  }
  const components=[Math.abs(axis.x),Math.abs(axis.y),Math.abs(axis.z)],dominant=components.indexOf(Math.max(...components));
  if(axis.getComponent(dominant)<0)axis.negate();
  return axis.normalize();
}

function interpolateProfile(values:number[]):number[]|null {
  const valid:number[]=[];
  for(let i=0;i<values.length;i++)if(Number.isFinite(values[i]))valid.push(i);
  if(valid.length<values.length*.35)return null;
  const result=values.slice();
  let cursor=0;
  for(let i=0;i<result.length;i++){
    if(Number.isFinite(result[i]))continue;
    while(cursor+1<valid.length&&valid[cursor+1]<i)cursor++;
    const before=valid[cursor],after=valid[Math.min(cursor+1,valid.length-1)];
    if(before===after)result[i]=result[before];
    else{
      const t=(i-before)/(after-before);
      result[i]=result[before]*(1-t)+result[after]*t;
    }
  }
  return result;
}

function movingResidual(values:number[],radius:number):number[] {
  const prefix=new Array(values.length+1).fill(0);
  for(let i=0;i<values.length;i++)prefix[i+1]=prefix[i]+values[i];
  return values.map((value,i)=>{
    const start=Math.max(0,i-radius),end=Math.min(values.length,i+radius+1);
    return value-(prefix[end]-prefix[start])/(end-start);
  });
}

function findIntervals(activity:number[],threshold:number):{start:number;end:number}[] {
  const active=activity.map(value=>value>threshold);
  for(let i=1;i<active.length-1;i++)if(!active[i]&&active[i-1]&&active[i+1])active[i]=true;
  const intervals:{start:number;end:number}[]=[];
  let start=-1;
  for(let i=0;i<=active.length;i++){
    if(i<active.length&&active[i]){if(start<0)start=i;}
    else if(start>=0){intervals.push({start,end:i-1});start=-1;}
  }
  return intervals;
}

function intervalCorrelation(residuals:number[][],start:number,end:number,lag:number):number {
  let correlation=0,used=0;
  for(const row of residuals){
    let sumA=0,sumB=0,sumAA=0,sumBB=0,sumAB=0,count=0;
    for(let i=start;i+lag<=end;i++){
      const a=row[i],b=row[i+lag];
      sumA+=a;sumB+=b;sumAA+=a*a;sumBB+=b*b;sumAB+=a*b;count++;
    }
    if(count<4)continue;
    const covariance=sumAB-sumA*sumB/count,varianceA=sumAA-sumA*sumA/count,varianceB=sumBB-sumB*sumB/count;
    if(varianceA<=1e-20||varianceB<=1e-20)continue;
    correlation+=covariance/Math.sqrt(varianceA*varianceB);used++;
  }
  return used?correlation/used:0;
}

function shiftedCorrelation(base:number[],other:number[],start:number,end:number,shift:number):number {
  const first=Math.max(start,start-shift),last=Math.min(end,end-shift);
  let sumA=0,sumB=0,sumAA=0,sumBB=0,sumAB=0,count=0;
  for(let i=first;i<=last;i++){
    const a=base[i],b=other[i+shift];
    sumA+=a;sumB+=b;sumAA+=a*a;sumBB+=b*b;sumAB+=a*b;count++;
  }
  if(count<8)return 0;
  const covariance=sumAB-sumA*sumB/count,varianceA=sumAA-sumA*sumA/count,varianceB=sumBB-sumB*sumB/count;
  return varianceA>1e-20&&varianceB>1e-20?covariance/Math.sqrt(varianceA*varianceB):0;
}

function inferHandedness(rows:number[][],start:number,end:number,lag:number):'right'|'left'|'unknown' {
  if(rows.length<5)return'unknown';
  const radius=Math.max(2,Math.round(lag*1.5)),base=movingResidual(rows[0],radius),quarter=movingResidual(rows[Math.floor(rows.length/4)],radius);
  const maxShift=Math.max(2,Math.floor(lag*.45));
  let bestShift=0,bestCorrelation=-Infinity,positive=-Infinity,negative=-Infinity;
  for(let shift=-maxShift;shift<=maxShift;shift++){
    const correlation=shiftedCorrelation(base,quarter,start,end,shift);
    if(shift>0)positive=Math.max(positive,correlation);
    if(shift<0)negative=Math.max(negative,correlation);
    if(correlation>bestCorrelation){bestCorrelation=correlation;bestShift=shift;}
  }
  if(bestCorrelation<.35||Math.abs(positive-negative)<.18||bestShift===0)return'unknown';
  return bestShift>0?'right':'left';
}

function classifyGender(mesh:THREE.Mesh,axis:THREE.Vector3,origin:THREE.Vector3,start:number,end:number,minRadius:number,maxRadius:number):{gender:'male'|'female'|'unknown';consistency:number} {
  const position=mesh.geometry.getAttribute('position'),index=mesh.geometry.getIndex();
  if(!position)return{gender:'unknown',consistency:0};
  const count=index?Math.floor(index.count/3):Math.floor(position.count/3),stride=Math.max(1,Math.ceil(count/150000));
  const point=(i:number)=>mesh.localToWorld(new THREE.Vector3().fromBufferAttribute(position,i));
  let weightedNormal=0,totalWeight=0;
  for(let triangle=0;triangle<count;triangle+=stride){
    const ids=[0,1,2].map(k=>index?index.getX(triangle*3+k):triangle*3+k);
    const a=point(ids[0]),b=point(ids[1]),c=point(ids[2]);
    const center=a.clone().add(b).add(c).multiplyScalar(1/3),delta=center.clone().sub(origin),axial=delta.dot(axis);
    if(axial<start||axial>end)continue;
    const radial=delta.addScaledVector(axis,-axial),radius=radial.length();
    if(radius<minRadius*.88||radius>maxRadius*1.12||radius<1e-12)continue;
    const cross=new THREE.Vector3().crossVectors(b.clone().sub(a),c.clone().sub(a)),area=cross.length()*.5;
    if(area<1e-14)continue;
    const normal=cross.normalize(),alignment=normal.dot(radial.normalize());
    if(Math.abs(alignment)<.12)continue;
    weightedNormal+=alignment*area;totalWeight+=Math.abs(alignment)*area;
  }
  if(totalWeight<=1e-12)return{gender:'unknown',consistency:0};
  const signed=weightedNormal/totalWeight,consistency=Math.abs(signed);
  return{gender:signed>.22?'male':signed<-.22?'female':'unknown',consistency};
}

/**
 * Detects a repeated helical ridge by unwrapping the cylindrical surface into
 * angular sectors and measuring axial periodicity within each sector.
 *
 * This is a mesh-screening heuristic, not CAD thread recognition: it cannot
 * certify a thread standard, fit, handedness, or manufacturing tolerance.
 */
export function detectThreadCandidates(root:THREE.Object3D):ThreadCandidate[] {
  root.updateWorldMatrix(true,true);
  const found:ThreadCandidate[]=[];
  root.traverse(object=>{
    if(!(object instanceof THREE.Mesh))return;
    const position=object.geometry.getAttribute('position');
    if(!position||position.count<300)return;
    object.updateWorldMatrix(true,false);
    const bounds=new THREE.Box3().setFromObject(object),size=bounds.getSize(new THREE.Vector3()),origin=bounds.getCenter(new THREE.Vector3());
    const stride=Math.max(1,Math.ceil(position.count/120000)),points:THREE.Vector3[]=[];
    for(let i=0;i<position.count;i+=stride)points.push(new THREE.Vector3().fromBufferAttribute(position,i).applyMatrix4(object.matrixWorld));
    if(points.length<200)return;
    const axis=principalAxis(points,origin,size);
    const helper=Math.abs(axis.x)<.8?new THREE.Vector3(1,0,0):new THREE.Vector3(0,1,0);
    const u=helper.addScaledVector(axis,-helper.dot(axis)).normalize(),v=new THREE.Vector3().crossVectors(axis,u).normalize();
    let minAxial=Infinity,maxAxial=-Infinity;
    const samples:{axial:number;angle:number;radius:number}[]=[];
    for(const point of points){
      const delta=point.clone().sub(origin),axial=delta.dot(axis),radial=delta.addScaledVector(axis,-axial),radius=radial.length();
      if(!Number.isFinite(radius)||radius<=1e-10)continue;
      const angle=Math.atan2(radial.dot(v),radial.dot(u));
      samples.push({axial,angle,radius});minAxial=Math.min(minAxial,axial);maxAxial=Math.max(maxAxial,axial);
    }
    const span=maxAxial-minAxial;
    if(!(span>1e-8)||samples.length<200)return;
    // Split the mesh's radial samples into independent cylindrical surface bands.
    // A single low/high envelope across the whole mesh merges cage ribs, inner
    // bores and outer threads, which destroys the periodic signal and diameter.
    const bins=512,sectors=16,radiusValues=samples.map(sample=>sample.radius).sort((a,b)=>a-b);
    const radiusMin=radiusValues[0],radiusMax=radiusValues[radiusValues.length-1],radiusSpan=radiusMax-radiusMin;
    if(!(radiusSpan>1e-8))return;
    const histogramSize=256,histogram=new Array(histogramSize).fill(0);
    for(const radius of radiusValues){
      const bin=Math.min(histogramSize-1,Math.max(0,Math.floor((radius-radiusMin)/radiusSpan*histogramSize)));
      histogram[bin]++;
    }
    const smoothHistogram=histogram.map((_,i)=>{
      let sum=0,count=0;
      for(let k=Math.max(0,i-2);k<=Math.min(histogramSize-1,i+2);k++){sum+=histogram[k];count++;}
      return sum/count;
    });
    const peakHeight=Math.max(...smoothHistogram),peakBins:number[]=[];
    for(let i=2;i<histogramSize-2;i++){
      if(smoothHistogram[i]>=peakHeight*.012&&smoothHistogram[i]>=smoothHistogram[i-1]&&smoothHistogram[i]>=smoothHistogram[i+1]){
        if(peakBins.length&&i-peakBins[peakBins.length-1]<4){
          if(smoothHistogram[i]>smoothHistogram[peakBins[peakBins.length-1]])peakBins[peakBins.length-1]=i;
        }else peakBins.push(i);
      }
    }
    if(!peakBins.length){
      let bestBin=0;
      for(let i=1;i<histogramSize;i++)if(smoothHistogram[i]>smoothHistogram[bestBin])bestBin=i;
      peakBins.push(bestBin);
    }
    // Retain the strongest distinct radial surfaces; periodicity below is the
    // actual thread test, so a rib or cage band cannot become a thread by itself.
    const selectedPeaks:number[]=[];
    for(const peak of peakBins.slice().sort((a,b)=>smoothHistogram[b]-smoothHistogram[a])){
      if(selectedPeaks.every(existing=>Math.abs(existing-peak)>=5))selectedPeaks.push(peak);
      if(selectedPeaks.length>=12)break;
    }
    selectedPeaks.sort((a,b)=>a-b);
    // A single helical surface naturally produces two radial histogram modes
    // (crest and root). Merge modes whose intervening valley remains populated;
    // keep genuinely separated bore/outer surfaces as independent candidates.
    const distinctPeaks:number[]=[];
    for(const peak of selectedPeaks){
      const previous=distinctPeaks[distinctPeaks.length-1];
      if(previous===undefined){distinctPeaks.push(peak);continue;}
      let valley=previous;
      for(let i=previous+1;i<peak;i++)if(smoothHistogram[i]<smoothHistogram[valley])valley=i;
      const lowerPeak=Math.min(smoothHistogram[previous],smoothHistogram[peak]);
      if(smoothHistogram[valley]>=lowerPeak*.22){
        if(smoothHistogram[peak]>smoothHistogram[previous])distinctPeaks[distinctPeaks.length-1]=peak;
      }else distinctPeaks.push(peak);
    }
    selectedPeaks.splice(0,selectedPeaks.length,...distinctPeaks);
    let leftValley=0;
    for(let i=1;i<=selectedPeaks[0];i++)if(smoothHistogram[i]<smoothHistogram[leftValley])leftValley=i;
    const radialBoundaries=[leftValley];
    for(let p=0;p<selectedPeaks.length-1;p++){
      const left=selectedPeaks[p],right=selectedPeaks[p+1];
      let valley=left;
      for(let i=left+1;i<right;i++)if(smoothHistogram[i]<smoothHistogram[valley])valley=i;
      radialBoundaries.push(valley);
    }
    let rightValley=histogramSize-1;
    for(let i=selectedPeaks[selectedPeaks.length-1]+1;i<histogramSize;i++)if(smoothHistogram[i]<smoothHistogram[rightValley])rightValley=i;
    radialBoundaries.push(rightValley);
    const axisCandidates:ThreadCandidate[]=[];
    for(let layer=0;layer<selectedPeaks.length;layer++){
      const lower=radiusMin+radialBoundaries[layer]*radiusSpan/histogramSize;
      const upper=radiusMin+(radialBoundaries[layer+1]+1)*radiusSpan/histogramSize;
      const layerSamples=samples.filter(sample=>sample.radius>=lower&&sample.radius<=upper);
      if(layerSamples.length<Math.max(180,samples.length*.0005))continue;
      const layerRadii=layerSamples.map(sample=>sample.radius).sort((a,b)=>a-b);
      const layerMin=layerRadii[Math.floor(layerRadii.length*.02)],layerMax=layerRadii[Math.floor(layerRadii.length*.98)];
      if(!(layerMax>layerMin)||layerMax-layerMin>Math.max(radiusMax*.18,radiusSpan*.025))continue;
      const cellCount=bins*sectors,lows=new Array(cellCount).fill(Infinity),highs=new Array(cellCount).fill(-Infinity);
      for(const sample of layerSamples){
        const axialBin=Math.min(bins-1,Math.max(0,Math.floor((sample.axial-minAxial)/span*bins)));
        const angleBin=Math.min(sectors-1,Math.max(0,Math.floor((sample.angle+Math.PI)/(Math.PI*2)*sectors)));
        const cell=angleBin*bins+axialBin;
        lows[cell]=Math.min(lows[cell],sample.radius);highs[cell]=Math.max(highs[cell],sample.radius);
      }
      const lowRows:number[][]=[],highRows:number[][]=[];
      for(let sector=0;sector<sectors;sector++){
        const low=interpolateProfile(lows.slice(sector*bins,(sector+1)*bins));
        const high=interpolateProfile(highs.slice(sector*bins,(sector+1)*bins));
        if(low)lowRows.push(low);
        if(high)highRows.push(high);
      }
      if(lowRows.length<Math.ceil(sectors*.55)||highRows.length<Math.ceil(sectors*.55))continue;
      let best:Interval|null=null,bestEnvelope:'low'|'high'='high',bestRows:number[][]|null=null;
      for(const envelope of ['high','low'] as const){
        const rows=envelope==='high'?highRows:lowRows;
        for(let lag=3;lag<=Math.floor(bins/5);lag++){
          const radius=Math.max(2,Math.round(lag*1.5)),residuals=rows.map(row=>movingResidual(row,radius));
          const activity=Array.from({length:bins},(_,i)=>Math.sqrt(residuals.reduce((sum,row)=>sum+row[i]*row[i],0)/residuals.length));
          const peak=Math.max(...activity);
          if(peak<span*1e-5)continue;
          const intervals=findIntervals(activity,Math.max(peak*.28,span*1e-5));
          for(const interval of intervals){
            const length=interval.end-interval.start+1,turns=length/lag;
            if(turns<2.5)continue;
            const correlation=intervalCorrelation(residuals,interval.start,interval.end,lag);
            if(correlation<.42)continue;
            const score=correlation*Math.min(1,turns/4);
            if(!best||score>best.score+.008||(Math.abs(score-best.score)<=.008&&lag<best.lag)){
              best={...interval,lag,correlation,score};bestEnvelope=envelope;bestRows=rows;
            }
          }
        }
      }
      if(!best||!bestRows)continue;
      const start=minAxial+best.start*span/bins,end=minAxial+(best.end+1)*span/bins,pitch=best.lag*span/bins,turns=(end-start)/pitch;
      if(turns<2.5||turns>120)continue;
      const selectedRadii=layerSamples.filter(sample=>sample.axial>=start&&sample.axial<=end).map(sample=>sample.radius);
      if(selectedRadii.length<80)continue;
      selectedRadii.sort((a,b)=>a-b);
      const minorDiameter=2*selectedRadii[Math.floor(selectedRadii.length*.05)],majorDiameter=2*selectedRadii[Math.floor(selectedRadii.length*.95)];
      if(!(majorDiameter>minorDiameter&&minorDiameter>0))continue;
      const pitchRatio=pitch/majorDiameter,depthRatio=(majorDiameter-minorDiameter)/majorDiameter;
      if(pitchRatio<.005||pitchRatio>.25||depthRatio<.003||depthRatio>.3)continue;
      const genderResult=classifyGender(object,axis,origin,start,end,minorDiameter*.5,majorDiameter*.5);
      const confidence=Math.min(.96,Math.max(0,(best.correlation-.32)/.62))*Math.min(1,turns/4),handedness=inferHandedness(bestRows,best.start,best.end,best.lag);
      const dominant=[Math.abs(axis.x),Math.abs(axis.y),Math.abs(axis.z)].indexOf(Math.max(Math.abs(axis.x),Math.abs(axis.y),Math.abs(axis.z)));
      const axisLabel=(['x','y','z'] as const)[dominant];
      const evidence='Independent radial surface '+(layer+1)+' · unwrapped '+bestEnvelope+' envelope repeats every '+pitch.toFixed(5)+' model units across '+turns.toFixed(1)+' turns; face-normal radial orientation '+(genderResult.gender==='male'?'outward':genderResult.gender==='female'?'inward':'ambiguous')+' and '+(handedness==='unknown'?'unknown handedness':handedness+'-hand rotation')+'. Verify against source CAD or measured hardware.';
      axisCandidates.push({
        axis:axisLabel,axisDirection:{x:axis.x,y:axis.y,z:axis.z},axisOrigin:{x:origin.x,y:origin.y,z:origin.z},
        majorDiameter,minorDiameter,pitch,turns,confidence,handedness,gender:genderResult.gender,
        axialStart:start,axialEnd:end,evidence,
      });
    }
    // Adjacent radial peaks can describe the same physical thread. Collapse only
    // near-identical detections; preserve distinct bore and outside diameters.
    for(const candidate of axisCandidates){
      const duplicate=found.some(existing=>{
        const pitchClose=Math.abs(existing.pitch-candidate.pitch)/Math.max(existing.pitch,candidate.pitch)<.08;
        const diameterClose=Math.abs(existing.majorDiameter-candidate.majorDiameter)/Math.max(existing.majorDiameter,candidate.majorDiameter)<.06;
        const overlap=Math.max(0,Math.min(existing.axialEnd,candidate.axialEnd)-Math.max(existing.axialStart,candidate.axialStart));
        const shorter=Math.min(existing.axialEnd-existing.axialStart,candidate.axialEnd-candidate.axialStart);
        return pitchClose&&diameterClose&&shorter>0&&overlap/shorter>.75;
      });
      if(!duplicate)found.push(candidate);
    }
  });
  return found.sort((a,b)=>b.confidence-a.confidence).slice(0,8);
}

/** Diameter used for the opposite connector's major thread diameter.
 * Internal major diameter is root-to-root; the mating external major diameter
 * is set slightly smaller. The reverse direction uses the female bore's
 * existing 1.5% radial clearance in createThreadedConnector.
 */
export function getMatingThreadDiameter(candidate:Pick<ThreadCandidate,'gender'|'majorDiameter'|'minorDiameter'>):number {
  const defaultDiametralClearance=0.015;
  return candidate.gender==='female'?candidate.majorDiameter*(1-defaultDiametralClearance):candidate.majorDiameter;
}
