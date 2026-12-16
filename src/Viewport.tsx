import { useEffect, useRef } from 'react';
import * as THREE from 'three';
import { STLLoader } from 'three/examples/jsm/loaders/STLLoader.js';
import { OBJLoader } from 'three/examples/jsm/loaders/OBJLoader.js';
import { GLTFLoader } from 'three/examples/jsm/loaders/GLTFLoader.js';

type GeometryDiagnostics={triangles:number;degenerateTriangles:number;boundaryEdges:number;nonManifoldEdges:number;connectedComponents:number;boundaryEdgePositions:number[];nonManifoldEdgePositions:number[]};
type Info={dimensions:string;meshes:number;format:string;diagnostics?:GeometryDiagnostics};
type Props={running:boolean;cutaway:boolean;showTracers:boolean;view:string;modelUrl:string|null;modelFormat:string;onModelInfo:(info:Info|null)=>void;onModelError:(error:string)=>void;selectionMode:boolean;units:string;selectedLoop:number|null;alignmentDirection:string;confirmedOpeningLoop:number|null;flowAxis:string;flowDirection:string;flowSpeed:number;flowDensity:number;tracerSize?:number;particleResetKey:number;showTopologyIssues:boolean;focusTopologyIssuesKey?:number;onFaceSelected:(detail:string)=>void};
type ViewState={scene:THREE.Scene;camera:THREE.PerspectiveCamera;renderer:THREE.WebGLRenderer;tracers:THREE.Mesh[];sample:THREE.Group;imported:THREE.Group|null;connector:THREE.Group|null;target:THREE.Vector3;radius:number;bounds:THREE.Box3|null};

export default function Viewport({running,cutaway,showTracers,view,modelUrl,modelFormat,onModelInfo,onModelError,selectionMode,units,selectedLoop,alignmentDirection,confirmedOpeningLoop,flowAxis,flowDirection,flowSpeed,flowDensity,tracerSize=1,particleResetKey,showTopologyIssues,focusTopologyIssuesKey=0,onFaceSelected}:Props){
 const host=useRef<HTMLDivElement>(null);const runningRef=useRef(running);runningRef.current=running;const selectionModeRef=useRef(selectionMode);selectionModeRef.current=selectionMode;const faceCallbackRef=useRef(onFaceSelected);faceCallbackRef.current=onFaceSelected;const flowAxisRef=useRef(flowAxis);flowAxisRef.current=flowAxis;const flowDirectionRef=useRef(flowDirection);flowDirectionRef.current=flowDirection;const flowSpeedRef=useRef(flowSpeed);flowSpeedRef.current=flowSpeed;const flowDensityRef=useRef(flowDensity);flowDensityRef.current=flowDensity;const showTracersRef=useRef(showTracers);showTracersRef.current=showTracers;const tracerSizeRef=useRef(tracerSize);tracerSizeRef.current=tracerSize;
 const state=useRef<ViewState|null>(null);const topologyOverlayRef=useRef<THREE.Group|null>(null);const showTopologyIssuesRef=useRef(showTopologyIssues);showTopologyIssuesRef.current=showTopologyIssues;const selectedFaceOverlay=useRef<THREE.Mesh|null>(null);const selectedBoundaryOverlay=useRef<THREE.LineSegments|null>(null);const selectedBoundaryHighlight=useRef<THREE.Line|null>(null);const alignmentPreviewRef=useRef<THREE.Group|null>(null);const patchNormalRef=useRef<THREE.Vector3|null>(null);const loopPointsRef=useRef<{points:THREE.Vector3[];closed:boolean;ambiguous:boolean;fitCenter:THREE.Vector3|null;fitNormal:THREE.Vector3|null;diameter:number|null;radialRms:number|null;radialMax:number|null;planeRms:number|null;planeMax:number|null}[]>([]);
 useEffect(()=>{
  if(!host.current)return;
  const scene=new THREE.Scene();scene.background=new THREE.Color('#111923');
  const camera=new THREE.PerspectiveCamera(42,1,.001,100000);camera.position.set(5.6,4.1,7.2);
  const renderer=new THREE.WebGLRenderer({antialias:true});renderer.setPixelRatio(Math.min(devicePixelRatio,2));renderer.localClippingEnabled=true;host.current.appendChild(renderer.domElement);
  scene.add(new THREE.HemisphereLight(0xc8dcff,0x202938,2));const key=new THREE.DirectionalLight(0xffffff,2.4);key.position.set(4,7,5);scene.add(key);
  const grid=new THREE.GridHelper(14,28,0x344355,0x243140);grid.position.y=-1.45;scene.add(grid);
  const sample=new THREE.Group();scene.add(sample);
  const wallMat=new THREE.MeshStandardMaterial({color:0x65788e,metalness:.45,roughness:.34,side:THREE.DoubleSide,clippingPlanes:[new THREE.Plane(new THREE.Vector3(0,0,1),0)]});
  const shell=new THREE.Mesh(new THREE.CylinderGeometry(1,1,7,64,1,true),wallMat);shell.rotation.z=Math.PI/2;shell.rotation.x=Math.PI/2;sample.add(shell);
  const rimMat=new THREE.MeshStandardMaterial({color:0x8fa4ba,metalness:.55,roughness:.3});
  for(const x of [-3.5,3.5]){const rim=new THREE.Mesh(new THREE.TorusGeometry(1,.055,12,64),rimMat);rim.rotation.y=Math.PI/2;rim.position.x=x;sample.add(rim);}
  const tracers:THREE.Mesh[]=[];const tracerMat=new THREE.MeshBasicMaterial({color:0x42d6e8});
  for(let i=0;i<180;i++){const m=new THREE.Mesh(new THREE.SphereGeometry(.025,8,8),tracerMat);m.position.set((Math.random()-.5)*7,(Math.random()-.5)*1.35,(Math.random()-.5)*1.35);scene.add(m);tracers.push(m);}
  const axes=new THREE.AxesHelper(1.2);axes.position.set(-4.1,-1.25,-1.3);scene.add(axes);
  const target=new THREE.Vector3(0,0,0);let radius=5; const raycaster=new THREE.Raycaster();const particleRaycaster=new THREE.Raycaster(); const pointer=new THREE.Vector2();
  const resize=()=>{if(!host.current)return;const w=host.current.clientWidth,h=host.current.clientHeight;camera.aspect=w/h;camera.updateProjectionMatrix();renderer.setSize(w,h);};resize();
  let drag=false,pan=false,moved=false,lastX=0,lastY=0,downX=0,downY=0;const el=renderer.domElement;
  const down=(e:PointerEvent)=>{drag=true;moved=false;pan=e.button===2;lastX=e.clientX;lastY=e.clientY;downX=e.clientX;downY=e.clientY;el.setPointerCapture(e.pointerId);};
  const move=(e:PointerEvent)=>{if(!drag)return;const dx=e.clientX-lastX,dy=e.clientY-lastY;if(Math.abs(e.clientX-downX)>4||Math.abs(e.clientY-downY)>4)moved=true;lastX=e.clientX;lastY=e.clientY;if(pan){const offset=camera.position.clone().sub(target);const right=new THREE.Vector3().crossVectors(offset,camera.up).normalize();const up=new THREE.Vector3().crossVectors(right,offset).normalize();const shift=right.multiplyScalar(-dx*radius*.0015).add(up.multiplyScalar(dy*radius*.0015));camera.position.add(shift);target.add(shift);}else{const offset=camera.position.clone().sub(target);offset.applyAxisAngle(new THREE.Vector3(0,1,0),-dx*.008);const right=new THREE.Vector3().crossVectors(offset,new THREE.Vector3(0,1,0)).normalize();offset.applyAxisAngle(right,dy*.008);camera.position.copy(target).add(offset);}camera.lookAt(target);};
  const up=()=>{drag=false;};const wheel=(e:WheelEvent)=>{const offset=camera.position.clone().sub(target);offset.multiplyScalar(e.deltaY>0?1.12:.89);camera.position.copy(target).add(offset);};const context=(e:Event)=>e.preventDefault(); const pick=(e:MouseEvent)=>{if(!selectionModeRef.current||moved)return;const rect=el.getBoundingClientRect();pointer.set(((e.clientX-rect.left)/rect.width)*2-1,-((e.clientY-rect.top)/rect.height)*2+1);raycaster.setFromCamera(pointer,camera);const hits=raycaster.intersectObjects(safeChildren(),true);if(!hits.length)return;const h=hits[0],obj=h.object as THREE.Mesh;const patch=h.faceIndex==null?null:analyzePlanarPatch(obj,h.faceIndex);if(!patch)return;if(selectedFaceOverlay.current){safelyDisposeOverlay(selectedFaceOverlay.current);state.current?.scene.remove(selectedFaceOverlay.current);}clearBoundaryOverlay(state.current?.scene,selectedBoundaryOverlay);clearBoundaryHighlight(state.current?.scene,selectedBoundaryHighlight);patchNormalRef.current=patch.normal.clone();loopPointsRef.current=patch.loops.map(loop=>({points:loop.points.map(p=>p.clone()),closed:loop.closed,ambiguous:loop.ambiguous,fitCenter:loop.fitCenter?.clone()??null,fitNormal:loop.fitNormal?.clone()??null,diameter:loop.diameter,radialRms:loop.radialRms,radialMax:loop.radialMax,planeRms:loop.planeRms,planeMax:loop.planeMax}));const geometry=new THREE.BufferGeometry();geometry.setAttribute('position',new THREE.Float32BufferAttribute(patch.vertices.flatMap(p=>[p.x,p.y,p.z]),3));geometry.computeVertexNormals();const marker=new THREE.Mesh(geometry,new THREE.MeshBasicMaterial({color:0x43e5f2,side:THREE.DoubleSide,transparent:true,opacity:.58,depthTest:false}));marker.renderOrder=20;state.current?.scene.add(marker);selectedFaceOverlay.current=marker;const boundaryPositions:number[]=[];for(const loop of patch.loops){const limit=loop.closed?loop.points.length:loop.points.length-1;for(let i=0;i<limit;i++){const a=loop.points[i],b=loop.points[(i+1)%loop.points.length];boundaryPositions.push(a.x,a.y,a.z,b.x,b.y,b.z);}}if(boundaryPositions.length){const boundaryGeometry=new THREE.BufferGeometry();boundaryGeometry.setAttribute('position',new THREE.Float32BufferAttribute(boundaryPositions,3));const boundary=new THREE.LineSegments(boundaryGeometry,new THREE.LineBasicMaterial({color:0xffa43a,depthTest:false,transparent:true,opacity:.95}));boundary.renderOrder=21;state.current?.scene.add(boundary);selectedBoundaryOverlay.current=boundary;}const c=patch.centroid,n=patch.normal;const loopLines=patch.loops.map((loop,i)=>'Loop '+(i+1)+': '+(loop.adjoiningFaceCount?loop.sidewallFaceCount+'/'+loop.adjoiningFaceCount+' adjoining faces have wall-like normals ('+(loop.sidewallRatio*100).toFixed(0)+'%)':'no adjoining wall faces found')+' · '+(loop.ambiguous?'ambiguous branch':'')+(loop.ambiguous?' · ':'')+(loop.closed?'closed':'open')+' · perimeter '+formatLength(loop.perimeter,units)+' · '+(loop.diameter===null?'circle fit unavailable':'candidate fitted diameter '+formatLength(loop.diameter,units)+(units==='unknown'?' · connector comparison unavailable until units are confirmed':' · difference from 0.500 in reference '+formatLength(Math.abs(loop.diameter-.5*unitsToScene(units)),units))+' · radial RMS '+formatLength(loop.radialRms??0,units)+' ('+(loop.radialRmsPercent??0).toFixed(2)+'% of radius) · max radial deviation '+formatLength(loop.radialMax??0,units)+' · plane RMS '+formatLength(loop.planeRms??0,units)+' · max plane deviation '+formatLength(loop.planeMax??0,units)+' · '+(loop.closed&&!loop.ambiguous&&loop.diameter!==null?'eligible for preliminary circular-fit review':'not eligible for preliminary circular-fit review')+' · no pass/fail tolerance configured'));const detail=['Mesh: '+(obj.name||obj.type)+' · seed face '+h.faceIndex,'Connected planar patch: '+patch.triangles+' triangles · area '+formatArea(patch.area,units),'Centroid: ('+[c.x,c.y,c.z].map(x=>x.toPrecision(5)).join(', ')+') model units','Surface normal: ('+[n.x,n.y,n.z].map(x=>x.toFixed(4)).join(', ')+')','Boundary loops: '+patch.loops.length,...loopLines,'These are geometric boundary candidates, not automatically classified as inlet openings. Confirm the intended loop and flow direction.'].join('\n');faceCallbackRef.current(detail)}; const safeChildren=()=>state.current?.imported?[state.current.imported]:[];
  el.addEventListener('pointerdown',down);el.addEventListener('click',pick);el.addEventListener('pointermove',move);el.addEventListener('pointerup',up);el.addEventListener('wheel',wheel);el.addEventListener('contextmenu',context);
  let alive=true;const animate=()=>{if(!alive)return;if(runningRef.current){const activeCount=Math.max(1,Math.min(tracers.length,Math.round(90*flowDensityRef.current)));for(let i=0;i<tracers.length;i++)tracers[i].visible=showTracersRef.current&&i<activeCount;const active=state.current;if(active?.imported&&active.bounds){const b=active.bounds,axis=flowAxisRef.current==='Y'?1:flowAxisRef.current==='Z'?2:0,sign=flowDirectionRef.current==='reverse'?-1:1,axes=[0,1,2],cross=axes.filter(i=>i!==axis),min=[b.min.x,b.min.y,b.min.z],max=[b.max.x,b.max.y,b.max.z],span=max[axis]-min[axis],step=Math.max(span/260,1e-5)*flowSpeedRef.current,margins=cross.map(i=>Math.max((max[i]-min[i])*.42,step)),spawn=(p:THREE.Mesh)=>{const coords=[b.min.x,b.min.y,b.min.z];coords[axis]=sign>0?min[axis]-step*2:max[axis]+step*2;coords[cross[0]]=min[cross[0]]+Math.random()*2*margins[0];coords[cross[1]]=min[cross[1]]+Math.random()*2*margins[1];p.position.set(coords[0],coords[1],coords[2]);};for(let particleIndex=0;particleIndex<activeCount;particleIndex++){const p=tracers[particleIndex];const direction=new THREE.Vector3();direction.setComponent(axis,sign);particleRaycaster.set(p.position,direction);particleRaycaster.far=step;const hit=particleRaycaster.intersectObject(active.imported,true)[0];if(hit)spawn(p);else{p.position.setComponent(axis,p.position.getComponent(axis)+step*sign);if(sign>0?p.position.getComponent(axis)>max[axis]+step:p.position.getComponent(axis)<min[axis]-step)spawn(p);}}}else{const axis=flowAxisRef.current==='Y'?1:flowAxisRef.current==='Z'?2:0,sign=flowDirectionRef.current==='reverse'?-1:1,min=[-3.5,-1,-1],max=[3.5,1,1],cross=[0,1,2].filter(i=>i!==axis),step=.018*flowSpeedRef.current;for(const p of tracers){p.position.setComponent(axis,p.position.getComponent(axis)+step*sign);const value=p.position.getComponent(axis);if(sign>0?value>max[axis]:value<min[axis]){const coords=[p.position.x,p.position.y,p.position.z];coords[axis]=sign>0?min[axis]:max[axis];coords[cross[0]]=min[cross[0]]+Math.random()*(max[cross[0]]-min[cross[0]]);coords[cross[1]]=min[cross[1]]+Math.random()*(max[cross[1]]-min[cross[1]]);p.position.set(coords[0],coords[1],coords[2]);}}}}renderer.render(scene,camera);requestAnimationFrame(animate);};animate();
  const observer=new ResizeObserver(resize);observer.observe(host.current);state.current={scene,camera,renderer,tracers,sample,imported:null,connector:null,target,radius,bounds:null};
  return()=>{alive=false;observer.disconnect();el.removeEventListener('pointerdown',down);el.removeEventListener('click',pick);el.removeEventListener('pointermove',move);el.removeEventListener('pointerup',up);el.removeEventListener('wheel',wheel);el.removeEventListener('contextmenu',context);clearSelectedFaceOverlay(scene,selectedFaceOverlay);clearTopologyOverlay(scene,topologyOverlayRef);clearBoundaryOverlay(scene,selectedBoundaryOverlay);clearBoundaryHighlight(scene,selectedBoundaryHighlight);clearAlignmentPreview(scene,alignmentPreviewRef);renderer.dispose();host.current?.removeChild(renderer.domElement);state.current=null;};
 },[]);
 useEffect(()=>{if(topologyOverlayRef.current)topologyOverlayRef.current.visible=showTopologyIssues;},[showTopologyIssues]);
 useEffect(()=>{const s=state.current,overlay=topologyOverlayRef.current;if(!s||!overlay||focusTopologyIssuesKey===0)return;const bounds=new THREE.Box3().setFromObject(overlay);if(bounds.isEmpty())return;const center=bounds.getCenter(new THREE.Vector3()),sphere=bounds.getBoundingSphere(new THREE.Sphere()),distance=Math.max(sphere.radius*2.8,.01),direction=s.camera.position.clone().sub(s.target).normalize();if(direction.lengthSq()<1e-8)direction.set(1,.72,1.28).normalize();s.target.copy(center);s.radius=Math.max(sphere.radius,.001);s.camera.near=Math.max(s.radius/10000,.000001);s.camera.far=Math.max(s.radius*100,100);s.camera.updateProjectionMatrix();s.camera.position.copy(center).addScaledVector(direction,distance);s.camera.lookAt(center);},[focusTopologyIssuesKey]);
 useEffect(()=>{const s=state.current;if(!s)return;for(const particle of s.tracers)particle.scale.setScalar(tracerSize);},[tracerSize]);
 useEffect(()=>{const s=state.current;if(!s)return;const axis=flowAxis==='Y'?1:flowAxis==='Z'?2:0,sign=flowDirection==='reverse'?-1:1,b=s.bounds,min=b?[b.min.x,b.min.y,b.min.z]:[-3.5,-1,-1],max=b?[b.max.x,b.max.y,b.max.z]:[3.5,1,1],cross=[0,1,2].filter(i=>i!==axis),step=Math.max((max[axis]-min[axis])/260,1e-5);for(const p of s.tracers){const coords=[p.position.x,p.position.y,p.position.z];coords[axis]=sign>0?min[axis]-step*2:max[axis]+step*2;for(const i of cross)coords[i]=min[i]+Math.random()*(max[i]-min[i]);p.position.set(coords[0],coords[1],coords[2]);}},[flowAxis,flowDirection,particleResetKey]);
 useEffect(()=>{const s=state.current;if(!s)return;clearBoundaryHighlight(s.scene,selectedBoundaryHighlight);if(selectedLoop===null||selectedLoop<0)return;const loop=loopPointsRef.current[selectedLoop];if(!loop||loop.points.length<2)return;const positions:number[]=[];const limit=loop.closed?loop.points.length:loop.points.length-1;for(let i=0;i<limit;i++){const a=loop.points[i],b=loop.points[(i+1)%loop.points.length];positions.push(a.x,a.y,a.z,b.x,b.y,b.z);}if(!positions.length)return;const geometry=new THREE.BufferGeometry();geometry.setAttribute('position',new THREE.Float32BufferAttribute(positions,3));const highlight=new THREE.LineSegments(geometry,new THREE.LineBasicMaterial({color:0x43e5f2,depthTest:false,transparent:true,opacity:1}));highlight.renderOrder=22;s.scene.add(highlight);selectedBoundaryHighlight.current=highlight;},[selectedLoop]);
 useEffect(()=>{const s=state.current;if(!s)return;clearAlignmentPreview(s.scene,alignmentPreviewRef);if(selectedLoop===null||selectedLoop<0||confirmedOpeningLoop!==selectedLoop||alignmentDirection==='unconfirmed')return;const loop=loopPointsRef.current[selectedLoop];if(!loop||!loop.closed||loop.points.length<3)return;const normal=loop.fitNormal?.clone()??patchNormalRef.current;if(!normal)return;const center=loop.fitCenter?.clone()??loop.points.reduce((sum,p)=>sum.add(p),new THREE.Vector3()).multiplyScalar(1/loop.points.length);const axis=normal.clone().multiplyScalar(alignmentDirection==='reverse'?-1:1).normalize();const scale=unitsToScene(units);const length=.4*scale,radius=.25*scale;const group=new THREE.Group();group.position.copy(center);group.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),axis);const sleeve=new THREE.Mesh(new THREE.CylinderGeometry(radius,radius,length,48,1,true),new THREE.MeshBasicMaterial({color:0xffb347,transparent:true,opacity:.28,side:THREE.DoubleSide,depthWrite:false}));sleeve.position.y=length/2;group.add(sleeve);const lip=new THREE.Mesh(new THREE.TorusGeometry(radius,.012*scale,10,48),new THREE.MeshBasicMaterial({color:0xffc36a,depthTest:false}));group.add(lip);const axisLine=new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(0,0,0),new THREE.Vector3(0,length,0)]),new THREE.LineBasicMaterial({color:0xffc36a,depthTest:false}));group.add(axisLine);group.traverse(o=>{if(o instanceof THREE.Mesh||o instanceof THREE.Line)o.renderOrder=23;});s.scene.add(group);alignmentPreviewRef.current=group;},[selectedLoop,alignmentDirection,confirmedOpeningLoop,units]);
 useEffect(()=>{
  const s=state.current;if(!s)return;
  clearSelectedFaceOverlay(s.scene,selectedFaceOverlay);clearTopologyOverlay(s.scene,topologyOverlayRef);clearBoundaryOverlay(s.scene,selectedBoundaryOverlay);clearBoundaryHighlight(s.scene,selectedBoundaryHighlight);clearAlignmentPreview(s.scene,alignmentPreviewRef);patchNormalRef.current=null;loopPointsRef.current=[];
  s.sample.visible=!modelUrl;
  if(!modelUrl){s.bounds=null;if(s.connector){s.scene.remove(s.connector);s.connector=null;}if(s.imported){s.scene.remove(s.imported);s.imported.traverse(o=>{if(o instanceof THREE.Mesh){o.geometry.dispose();const mats=Array.isArray(o.material)?o.material:[o.material];mats.forEach(m=>m.dispose());}});s.imported=null;}s.target.set(0,0,0);s.radius=5;onModelInfo(null);return;}
  let cancelled=false;
  const finish=(root:THREE.Object3D)=>{
   if(cancelled)return;
   const group=new THREE.Group();group.add(root);
   const box=new THREE.Box3().setFromObject(group);
   if(box.isEmpty()){onModelError('The file loaded but contains no renderable geometry.');return;}
   const size=box.getSize(new THREE.Vector3());const center=box.getCenter(new THREE.Vector3());
   // Preserve source coordinates and scale. Only the camera changes to fit the imported bounds.
   group.traverse(o=>{if(o instanceof THREE.Mesh){o.castShadow=true;o.receiveShadow=true;if(Array.isArray(o.material))o.material.forEach(m=>{m.side=THREE.DoubleSide});else o.material.side=THREE.DoubleSide;}});
   if(s.imported){s.scene.remove(s.imported);s.imported.traverse(o=>{if(o instanceof THREE.Mesh){o.geometry.dispose();const mats=Array.isArray(o.material)?o.material:[o.material];mats.forEach(m=>m.dispose());}});}
   s.imported=group;s.bounds=box.clone();const axis=flowAxisRef.current==='Y'?1:flowAxisRef.current==='Z'?2:0,sign=flowDirectionRef.current==='reverse'?-1:1,mins=[box.min.x,box.min.y,box.min.z],maxs=[box.max.x,box.max.y,box.max.z],cross=[0,1,2].filter(i=>i!==axis),step=Math.max((maxs[axis]-mins[axis])/260,1e-5);for(const p of s.tracers){const coords=[box.min.x,box.min.y,box.min.z];coords[axis]=sign>0?mins[axis]-step*2:maxs[axis]+step*2;for(const i of cross)coords[i]=mins[i]+(Math.random()-.5)*(maxs[i]-mins[i])*.84;p.position.set(coords[0],coords[1],coords[2]);}s.scene.add(group); if(s.connector)s.scene.remove(s.connector); const connector=new THREE.Group(); const unitScale=unitsToScene(units); const length=.4*unitScale; const radiusConnector=.25*unitScale; const sleeve=new THREE.Mesh(new THREE.CylinderGeometry(radiusConnector,radiusConnector,length,48,1,true),new THREE.MeshStandardMaterial({color:0x36c7d5,transparent:true,opacity:.24,side:THREE.DoubleSide,depthWrite:false})); sleeve.rotation.z=Math.PI/2; sleeve.position.set(box.max.x-length/2,center.y,center.z); connector.add(sleeve); const lip=new THREE.Mesh(new THREE.TorusGeometry(radiusConnector,.012*unitScale,10,48),new THREE.MeshBasicMaterial({color:0x53dce8,transparent:true,opacity:.65,depthWrite:false})); lip.rotation.y=Math.PI/2; lip.position.set(box.max.x-length,center.y,center.z); connector.add(lip); s.scene.add(connector); s.connector=connector; s.target.copy(center);
   const sphere=box.getBoundingSphere(new THREE.Sphere());s.radius=Math.max(sphere.radius,.001);
   const distance=Math.max(s.radius*2.7,.05);const direction=new THREE.Vector3(1,.72,1.28).normalize();
   s.camera.near=Math.max(s.radius/10000,.000001);s.camera.far=Math.max(s.radius*100,100);s.camera.updateProjectionMatrix();
   s.camera.position.copy(center).addScaledVector(direction,distance);s.camera.lookAt(center);
   const diagnostics=analyzeGeometry(root);const topology=new THREE.Group();const addIssueLines=(positions:number[],color:number)=>{if(!positions.length)return;const geometry=new THREE.BufferGeometry();geometry.setAttribute('position',new THREE.Float32BufferAttribute(positions,3));const lines=new THREE.LineSegments(geometry,new THREE.LineBasicMaterial({color,depthTest:false,transparent:true,opacity:1}));lines.renderOrder=24;topology.add(lines);};addIssueLines(diagnostics.boundaryEdgePositions,0xffa43a);addIssueLines(diagnostics.nonManifoldEdgePositions,0xff3b81);topology.visible=showTopologyIssuesRef.current;s.scene.add(topology);topologyOverlayRef.current=topology;onModelInfo({dimensions:`${size.x.toPrecision(5)} × ${size.y.toPrecision(5)} × ${size.z.toPrecision(5)}`,meshes:countMeshes(root),format:modelFormat,diagnostics});
  };
  const fail=(e:unknown)=>{if(!cancelled)onModelError(e instanceof Error?e.message:'Unable to load this model file.');};
  if(modelFormat==='STL'){new STLLoader().load(modelUrl,g=>{const m=new THREE.Mesh(g,new THREE.MeshStandardMaterial({color:0x8299b1,metalness:.2,roughness:.55,side:THREE.DoubleSide}));finish(m);},undefined,fail);}
  else if(modelFormat==='OBJ')new OBJLoader().load(modelUrl,finish,undefined,fail);
  else new GLTFLoader().load(modelUrl,g=>finish(g.scene),undefined,fail);
  return()=>{cancelled=true;};
 },[modelUrl,modelFormat,units,onModelInfo,onModelError]);
 useEffect(()=>{const s=state.current;if(!s)return;const clip=cutaway?[new THREE.Plane(new THREE.Vector3(0,0,1),0)]:[];const connectorIds=new Set<number>();s.connector?.traverse(o=>connectorIds.add(o.id));s.scene.traverse(o=>{if(connectorIds.has(o.id))return;if(o instanceof THREE.Mesh){const mats=Array.isArray(o.material)?o.material:[o.material];mats.forEach(m=>{m.clippingPlanes=clip;});}});s.tracers.forEach((t,i)=>t.visible=showTracers&&i<Math.max(1,Math.min(s.tracers.length,Math.round(90*flowDensity))));},[cutaway,showTracers,modelUrl,flowDensity]);
 useEffect(()=>{const s=state.current;if(!s)return;const d=s.radius;const presets:Record<string,THREE.Vector3>={'Perspective':new THREE.Vector3(1,.72,1.28),'Inlet / Side':new THREE.Vector3(0,.12,1),'Outlet':new THREE.Vector3(0,.12,-1),'Top':new THREE.Vector3(0,1,.01),'Bottom':new THREE.Vector3(0,-1,.01),'Front':new THREE.Vector3(1,.12,0),'Rear':new THREE.Vector3(-1,.12,0)};const direction=(presets[view]??presets.Perspective).clone().normalize();s.camera.position.copy(s.target).addScaledVector(direction,Math.max(d*2.7,.05));s.camera.lookAt(s.target);},[view]);
 return <div className="viewport" ref={host}><div className="viewport-overlay">{modelUrl?'IMPORTED MODEL':'SAMPLE GEOMETRY'} <span>·</span> VIEWPORT PREVIEW</div></div>;
}

type BoundaryLoop={points:THREE.Vector3[];closed:boolean;ambiguous:boolean;perimeter:number;diameter:number|null;radialRms:number|null;radialMax:number|null;radialRmsPercent:number|null;planeRms:number|null;planeMax:number|null;fitCenter:THREE.Vector3|null;fitNormal:THREE.Vector3|null;adjoiningFaceCount:number;sidewallFaceCount:number;sidewallRatio:number};
type PlanarPatch={vertices:THREE.Vector3[];triangles:number;area:number;centroid:THREE.Vector3;normal:THREE.Vector3;loops:BoundaryLoop[]};
function analyzePlanarPatch(mesh:THREE.Mesh,seed:number):PlanarPatch|null{
 const pos=mesh.geometry?.getAttribute('position');if(!pos)return null;
 const index=mesh.geometry.index;const count=index?index.count/3:pos.count/3;if(seed<0||seed>=count)return null;
 mesh.updateWorldMatrix(true,false);
 const triangles:{p:THREE.Vector3[];normal:THREE.Vector3;area:number;centroid:THREE.Vector3}[]=[];
 const edgeMap=new Map<string,number[]>();const quant=(()=>{const b=new THREE.Box3().setFromObject(mesh);return Math.max(b.getSize(new THREE.Vector3()).length()*1e-7,1e-9);})();
 const vertex=(i:number)=>mesh.localToWorld(new THREE.Vector3().fromBufferAttribute(pos,i));
 const key=(p:THREE.Vector3)=>[p.x,p.y,p.z].map(x=>Math.round(x/quant)).join(',');
 for(let t=0;t<count;t++){const ids=[0,1,2].map(k=>index?index.getX(t*3+k):t*3+k);const p=ids.map(vertex);const cross=new THREE.Vector3().crossVectors(p[1].clone().sub(p[0]),p[2].clone().sub(p[0]));const area=cross.length()*.5;const normal=cross.normalize();const centroid=p[0].clone().add(p[1]).add(p[2]).multiplyScalar(1/3);triangles.push({p,normal,area,centroid});for(let k=0;k<3;k++){const a=key(p[k]),b=key(p[(k+1)%3]),edge=a<b?a+'|'+b:b+'|'+a;const list=edgeMap.get(edge)??[];list.push(t);edgeMap.set(edge,list);}}
 const adjacency=Array.from({length:count},()=>new Set<number>());for(const list of edgeMap.values())for(const a of list)for(const b of list)if(a!==b)adjacency[a].add(b);
 const base=triangles[seed],planeTolerance=Math.max(new THREE.Box3().setFromObject(mesh).getSize(new THREE.Vector3()).length()*5e-4,quant*10),cos=Math.cos(6*Math.PI/180);const accepted=(i:number)=>{const tr=triangles[i];return tr.normal.dot(base.normal)>=cos&&tr.p.every(p=>Math.abs(p.clone().sub(base.p[0]).dot(base.normal))<=planeTolerance);};
 const seen=new Set<number>([seed]),queue=[seed];for(let q=0;q<queue.length;q++)for(const next of adjacency[queue[q]])if(!seen.has(next)&&accepted(next)){seen.add(next);queue.push(next);}
 const vertices:THREE.Vector3[]=[];let area=0;const centroid=new THREE.Vector3(),normal=new THREE.Vector3();for(const i of seen){const tr=triangles[i];vertices.push(...tr.p);area+=tr.area;centroid.addScaledVector(tr.centroid,tr.area);normal.addScaledVector(tr.normal,tr.area);}if(area<=0)return null;centroid.multiplyScalar(1/area);normal.normalize();const loops=traceBoundaryLoops(seen,triangles,key);return{vertices,triangles:seen.size,area,centroid,normal,loops};
}
function traceBoundaryLoops(seen:Set<number>,triangles:{p:THREE.Vector3[]}[],key:(p:THREE.Vector3)=>string):BoundaryLoop[]{
 const edges:{a:THREE.Vector3;b:THREE.Vector3;ka:string;kb:string;used:boolean}[]=[];const counts=new Map<string,{count:number;a:THREE.Vector3;b:THREE.Vector3;ka:string;kb:string}>();
 for(const t of seen){const p=triangles[t].p;for(let k=0;k<3;k++){const a=p[k],b=p[(k+1)%3],ka=key(a),kb=key(b),id=ka<kb?ka+'|'+kb:kb+'|'+ka;const entry=counts.get(id);if(entry)entry.count++;else counts.set(id,{count:1,a,b,ka,kb});}}
 for(const e of counts.values())if(e.count===1)edges.push({...e,used:false});
 const links=new Map<string,number[]>();edges.forEach((e,i)=>{for(const k of [e.ka,e.kb]){const a=links.get(k)??[];a.push(i);links.set(k,a);}});
 const allEdgeFaces=new Map<string,number[]>();
 for(let ti=0;ti<triangles.length;ti++){const p=triangles[ti].p;for(let k=0;k<3;k++){const a=key(p[k]),b=key(p[(k+1)%3]),id=a<b?a+'|'+b:b+'|'+a;const list=allEdgeFaces.get(id)??[];list.push(ti);allEdgeFaces.set(id,list);}}
 const seedTriangle=triangles[seen.values().next().value as number];
 const patchNormal=new THREE.Vector3().crossVectors(seedTriangle.p[1].clone().sub(seedTriangle.p[0]),seedTriangle.p[2].clone().sub(seedTriangle.p[0])).normalize();
 const loops:BoundaryLoop[]=[];
 const walk=(seedEdge:number,startKey:string)=>{
  if(edges[seedEdge].used)return;
  let at=startKey;const first=edges[seedEdge];first.used=true;
  const startPoint=first.ka===at?first.a:first.b;
  const nextPoint=first.ka===at?first.b:first.a;
  const points=[startPoint,nextPoint];at=first.ka===at?first.kb:first.ka;
  let closed=false,ambiguous=(links.get(startKey)?.length??0)!==2,guard=0;
  while(guard++<=edges.length){
   if(at===startKey){closed=true;break;}
   const incident=links.get(at)??[];
   if(incident.length!==2){ambiguous=true;break;}
   const next=incident.find(i=>!edges[i].used);
   if(next===undefined)break;
   const edge=edges[next];edge.used=true;
   const forward=edge.ka===at;
   points.push(forward?edge.b:edge.a);at=forward?edge.kb:edge.ka;
  }
  if(closed&&points.length>1)points.pop();
  if(ambiguous)closed=false;
  let perimeter=0;
  for(let i=0;i<(closed?points.length:points.length-1);i++)perimeter+=points[i].distanceTo(points[(i+1)%points.length]);
  const fit=closed&&points.length>=3?fitLoopCircle(points):null;
  const adjoiningFaces=new Set<number>();
  for(let i=0;i<(closed?points.length:points.length-1);i++){const a=key(points[i]),b=key(points[(i+1)%points.length]),id=a<b?a+'|'+b:b+'|'+a;for(const face of allEdgeFaces.get(id)??[])if(!seen.has(face))adjoiningFaces.add(face);}
  let sidewallFaces=0;
  for(const face of adjoiningFaces){const p=triangles[face].p;const normal=new THREE.Vector3().crossVectors(p[1].clone().sub(p[0]),p[2].clone().sub(p[0])).normalize();if(Math.abs(normal.dot(patchNormal))<.35)sidewallFaces++;}
  const sidewallRatio=adjoiningFaces.size?sidewallFaces/adjoiningFaces.size:0;
  loops.push({points,closed,ambiguous,perimeter,diameter:fit?.diameter??null,radialRms:fit?.radialRms??null,radialMax:fit?.radialMax??null,radialRmsPercent:fit?.radialRmsPercent??null,planeRms:fit?.planeRms??null,planeMax:fit?.planeMax??null,fitCenter:fit?.center??null,fitNormal:fit?.normal??null,adjoiningFaceCount:adjoiningFaces.size,sidewallFaceCount:sidewallFaces,sidewallRatio});
 };
 // Start at branch/end vertices first so every branch arm is retained as its own explicit chain.
 for(const [vertex,incident] of links)if(incident.length!==2)for(const edge of incident)walk(edge,vertex);
 // Remaining unused edges can only belong to closed degree-two cycles.
 for(let edge=0;edge<edges.length;edge++)if(!edges[edge].used)walk(edge,edges[edge].ka);
 return loops;
}
function fitLoopCircle(points:THREE.Vector3[]):{center:THREE.Vector3;normal:THREE.Vector3;diameter:number;radialRms:number;radialMax:number;radialRmsPercent:number;planeRms:number;planeMax:number}|null{
 if(points.length<3)return null;
 const origin=points.reduce((sum,p)=>sum.add(p),new THREE.Vector3()).multiplyScalar(1/points.length),normal=new THREE.Vector3();
 for(let i=0;i<points.length;i++)normal.add(new THREE.Vector3().crossVectors(points[i].clone().sub(origin),points[(i+1)%points.length].clone().sub(origin)));
 if(normal.lengthSq()<1e-18)return null;normal.normalize();
 let u=new THREE.Vector3(),longest=0;
 for(let i=0;i<points.length;i++){const edge=points[(i+1)%points.length].clone().sub(points[i]).projectOnPlane(normal);if(edge.lengthSq()>longest){longest=edge.lengthSq();u.copy(edge);}}
 if(longest<1e-18)return null;u.normalize();const v=new THREE.Vector3().crossVectors(normal,u).normalize();
 const xyz=points.map(p=>{const d=p.clone().sub(origin);return{x:d.dot(u),y:d.dot(v),plane:d.dot(normal)};});
 const m=[[0,0,0,0],[0,0,0,0],[0,0,0,0]];
 for(const p of xyz){const row=[p.x,p.y,1],rhs=-(p.x*p.x+p.y*p.y);for(let i=0;i<3;i++){for(let j=0;j<3;j++)m[i][j]+=row[i]*row[j];m[i][3]+=row[i]*rhs;}}
 for(let i=0;i<3;i++){let pivot=i;for(let j=i+1;j<3;j++)if(Math.abs(m[j][i])>Math.abs(m[pivot][i]))pivot=j;if(Math.abs(m[pivot][i])<1e-12)return null;[m[i],m[pivot]]=[m[pivot],m[i]];const d=m[i][i];for(let j=i;j<4;j++)m[i][j]/=d;for(let k=0;k<3;k++)if(k!==i){const q=m[k][i];for(let j=i;j<4;j++)m[k][j]-=q*m[i][j];}}
 const cx=-m[0][3]/2,cy=-m[1][3]/2,r2=cx*cx+cy*cy-m[2][3];if(!(r2>0)||!Number.isFinite(r2))return null;
 const radius=Math.sqrt(r2),center=origin.clone().addScaledVector(u,cx).addScaledVector(v,cy),radial=points.map(p=>Math.abs(p.distanceTo(center)-radius)),plane=xyz.map(p=>Math.abs(p.plane));
 const radialRms=Math.sqrt(radial.reduce((s,e)=>s+e*e,0)/radial.length),planeRms=Math.sqrt(plane.reduce((s,e)=>s+e*e,0)/plane.length);
 return{center,normal:normal.clone(),diameter:2*radius,radialRms,radialMax:Math.max(...radial),radialRmsPercent:radius>0?radialRms/radius*100:0,planeRms,planeMax:Math.max(...plane)};
}
function formatArea(area:number,units:string){const suffix=units==='mm'?'mm²':units==='cm'?'cm²':units==='m'?'m²':units==='in'?'in²':'model units²';return area.toPrecision(5)+' '+suffix;}
function formatLength(length:number,units:string){const suffix=units==='mm'?'mm':units==='cm'?'cm':units==='m'?'m':units==='in'?'in':'model units';return length.toPrecision(5)+' '+suffix;}

function clearTopologyOverlay(scene:THREE.Scene,ref:{current:THREE.Group|null}){const group=ref.current;if(!group)return;scene.remove(group);group.traverse(o=>{if(o instanceof THREE.LineSegments){o.geometry.dispose();const materials=Array.isArray(o.material)?o.material:[o.material];materials.forEach(m=>m.dispose());}});ref.current=null;}
function clearAlignmentPreview(scene:THREE.Scene,ref:{current:THREE.Group|null}){const group=ref.current;if(!group)return;scene.remove(group);group.traverse(o=>{if(o instanceof THREE.Mesh||o instanceof THREE.Line){o.geometry.dispose();const materials=Array.isArray(o.material)?o.material:[o.material];materials.forEach(m=>m.dispose());}});ref.current=null;}
function clearSelectedFaceOverlay(scene:THREE.Scene,ref:{current:THREE.Mesh|null}){const mesh=ref.current;if(!mesh)return;scene.remove(mesh);safelyDisposeOverlay(mesh);ref.current=null;}
function safelyDisposeOverlay(mesh:THREE.Mesh){mesh.geometry.dispose();const materials=Array.isArray(mesh.material)?mesh.material:[mesh.material];materials.forEach(material=>material.dispose());}
function clearBoundaryHighlight(scene:THREE.Scene|undefined,ref:{current:THREE.Line|null}){const line=ref.current;if(!line)return;if(scene)scene.remove(line);line.geometry.dispose();const materials=Array.isArray(line.material)?line.material:[line.material];materials.forEach(material=>material.dispose());ref.current=null;}
function clearBoundaryOverlay(scene:THREE.Scene|undefined,ref:{current:THREE.LineSegments|null}){const line=ref.current;if(!line)return;if(scene)scene.remove(line);line.geometry.dispose();const materials=Array.isArray(line.material)?line.material:[line.material];materials.forEach(material=>material.dispose());ref.current=null;}
function unitsToScene(units:string){return units==='mm'?25.4:units==='cm'?2.54:units==='m'?0.0254:1;}
function analyzeGeometry(root:THREE.Object3D):GeometryDiagnostics{
 root.updateWorldMatrix(true,true);
 const bounds=new THREE.Box3().setFromObject(root),diagonal=Math.max(bounds.getSize(new THREE.Vector3()).length(),1e-9),quant=Math.max(diagonal*1e-7,1e-10),edgeFaces=new Map<string,{faces:number[];a:THREE.Vector3;b:THREE.Vector3}>(),triangles:{degenerate:boolean}[]=[];
 const vertexKey=(p:THREE.Vector3)=>[p.x,p.y,p.z].map(v=>Math.round(v/quant)).join(',');
 root.traverse(object=>{
  if(!(object instanceof THREE.Mesh))return;
  const position=object.geometry.getAttribute('position');if(!position)return;
  const index=object.geometry.index,count=index?Math.floor(index.count/3):Math.floor(position.count/3);
  for(let t=0;t<count;t++){
   const ids=[0,1,2].map(k=>index?index.getX(t*3+k):t*3+k);
   const points=ids.map(i=>object.localToWorld(new THREE.Vector3().fromBufferAttribute(position,i)));
   const area2=new THREE.Vector3().crossVectors(points[1].clone().sub(points[0]),points[2].clone().sub(points[0])).length();
   const id=triangles.length;triangles.push({degenerate:!Number.isFinite(area2)||area2<=diagonal*diagonal*1e-12});
   for(let k=0;k<3;k++){const a=vertexKey(points[k]),b=vertexKey(points[(k+1)%3]);if(a===b)continue;const key=a<b?a+'|'+b:b+'|'+a,entry=edgeFaces.get(key)??{faces:[],a:points[k].clone(),b:points[(k+1)%3].clone()};entry.faces.push(id);edgeFaces.set(key,entry);}
  }
 });
 const adjacency=Array.from({length:triangles.length},()=>new Set<number>());let boundaryEdges=0,nonManifoldEdges=0;const boundaryEdgePositions:number[]=[],nonManifoldEdgePositions:number[]=[];
 for(const edge of edgeFaces.values()){
  const faces=edge.faces;if(faces.length===1){boundaryEdges++;if(boundaryEdgePositions.length<30000)boundaryEdgePositions.push(edge.a.x,edge.a.y,edge.a.z,edge.b.x,edge.b.y,edge.b.z);}else if(faces.length>2){nonManifoldEdges++;if(nonManifoldEdgePositions.length<30000)nonManifoldEdgePositions.push(edge.a.x,edge.a.y,edge.a.z,edge.b.x,edge.b.y,edge.b.z);}
  for(const a of faces)for(const b of faces)if(a!==b)adjacency[a].add(b);
 }
 const visited=new Uint8Array(triangles.length);let connectedComponents=0;
 for(let i=0;i<triangles.length;i++){if(visited[i])continue;connectedComponents++;const stack=[i];visited[i]=1;while(stack.length){const at=stack.pop()!;for(const next of adjacency[at])if(!visited[next]){visited[next]=1;stack.push(next);}}}
 return{triangles:triangles.length,degenerateTriangles:triangles.filter(t=>t.degenerate).length,boundaryEdges,nonManifoldEdges,connectedComponents,boundaryEdgePositions,nonManifoldEdgePositions};
}
function countMeshes(root:THREE.Object3D){let n=0;root.traverse(o=>{if(o instanceof THREE.Mesh)n++;});return n;}
