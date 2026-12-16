import { useEffect, useRef, useState } from 'react';
import Viewport from './Viewport';

type ModelInfo = { dimensions: string; meshes: number; format: string };
type Units = 'in'|'mm'|'cm'|'m'|'unknown';
const unitScale:Record<Units,number>={in:1,mm:1/25.4,cm:1/2.54,m:1/0.0254,unknown:1};
const unitLabel:Record<Units,string>={in:'in',mm:'mm',cm:'cm',m:'m',unknown:'file units'};
export default function App() {
  const [running,setRunning]=useState(true),[cutaway,setCutaway]=useState(true),[view,setView]=useState('Perspective'),[showTracers,setShowTracers]=useState(true);
  const [modelUrl,setModelUrl]=useState<string|null>(null),[modelName,setModelName]=useState('Sample duct'),[modelFormat,setModelFormat]=useState(''),[modelInfo,setModelInfo]=useState<ModelInfo|null>(null),[importError,setImportError]=useState('');
  const [units,setUnits]=useState<Units>('unknown');
  const input=useRef<HTMLInputElement>(null);
  useEffect(()=>()=>{if(modelUrl)URL.revokeObjectURL(modelUrl)},[modelUrl]);
  const chooseFile=(file?:File)=>{if(!file)return;const ext=file.name.split('.').pop()?.toLowerCase()??'';if(!['stl','obj','glb','gltf'].includes(ext)){setImportError('Unsupported file. Choose STL, OBJ, GLB, or glTF.');return;}setImportError('');setModelInfo(null);setModelName(file.name);setModelFormat(ext.toUpperCase());setUnits('unknown');setModelUrl(URL.createObjectURL(file));};
  const displayBounds=()=>{if(!modelInfo)return '—';const raw=modelInfo.dimensions.split(' × ').map(Number);if(units==='unknown')return `${modelInfo.dimensions} (unverified)`;const factor=unitScale[units];return raw.map(v=>(v*factor).toFixed(4)).join(' × ')+` ${unitLabel[units]}`;};
  return <main className="app-shell">
    <header className="topbar"><div className="brand"><span className="brand-mark">P</span><div><strong>POP</strong><small>PARTICLE / AIRFLOW VISUALIZATION</small></div></div><div className="top-status"><span className="dot"/> GEOMETRY PREVIEW <span className="divider"/> NOT A SOLVER RESULT</div></header>
    <section className="workspace">
      <aside className="sidebar"><div className="panel-heading">WORKSPACE</div><button className="nav-item active">◈ <span>3D Viewport</span></button><button className="nav-item active" onClick={()=>input.current?.click()}>▧ <span>Geometry Import</span></button><button className="nav-item" disabled>⌁ <span>Simulation Setup</span><em>Later</em></button>
        <input ref={input} className="file-input" type="file" accept=".stl,.obj,.glb,.gltf" onChange={e=>chooseFile(e.target.files?.[0])}/>
        <div className="side-section"><div className="panel-heading">GEOMETRY</div><button className="import-button" onClick={()=>input.current?.click()}>＋ Import 3D model</button><p className="help-text">STL · OBJ · GLB · glTF</p>{importError&&<p className="error-text">{importError}</p>}<button className="text-button" onClick={()=>{setModelUrl(null);setModelName('Sample duct');setModelFormat('');setModelInfo(null);setImportError('');setUnits('unknown');}}>Restore sample geometry</button></div>
        <div className="side-section"><div className="panel-heading">VIEW CONTROLS</div><label className="control-label">CAMERA PRESET</label><select value={view} onChange={e=>setView(e.target.value)}>{['Perspective','Inlet / Side','Outlet','Top','Bottom','Front','Rear'].map(v=><option key={v}>{v}</option>)}</select><label className="toggle"><input type="checkbox" checked={cutaway} onChange={e=>setCutaway(e.target.checked)}/> <span>Cutaway preview</span></label><label className="toggle"><input type="checkbox" checked={showTracers} onChange={e=>setShowTracers(e.target.checked)}/> <span>Show demo tracers</span></label></div>
        <div className="sidebar-foot">POP · EARLY WORKSPACE<br/>Geometry import prototype</div>
      </aside>
      <section className="viewport-column"><div className="viewport-toolbar"><div><strong>3D WORKSPACE</strong><span className="crumb"> / {modelName}</span></div><div className="toolbar-actions"><button onClick={()=>setRunning(!running)}>{running?'Ⅱ Pause':'▶ Resume'}</button><button onClick={()=>setView('Perspective')}>Reset view</button></div></div>
        <Viewport running={running} cutaway={cutaway} showTracers={showTracers} view={view} modelUrl={modelUrl} modelFormat={modelFormat} onModelInfo={setModelInfo} onModelError={setImportError}/>
        <div className="viewport-footer"><span><i className="legend wall"/> Imported geometry</span><span><i className="legend flow"/> Demo tracers</span><span>Drag: orbit · Wheel: zoom · Right-drag: pan</span></div>
      </section>
      <aside className="inspector"><div className="panel-heading">INSPECTOR</div><h3>{modelName}</h3><p className="subtle">{modelUrl?'Imported model preview':'Procedural demonstration geometry'}</p><div className="inspector-block"><h4>IMPORT DETAILS</h4><div className="metric"><span>Format</span><b>{modelFormat||'Built-in'}</b></div><div className="metric"><span>Meshes</span><b>{modelInfo?.meshes??'—'}</b></div><div className="metric"><span>Bounds</span><b>{displayBounds()}</b></div><div className="metric"><span>Source units</span><b className="muted">{units==='unknown'?'Unconfirmed':unitLabel[units]}</b></div>
        {modelUrl&&<><label className="control-label" htmlFor="model-units">MODEL FILE UNITS</label><select id="model-units" value={units} onChange={e=>setUnits(e.target.value as Units)}><option value="unknown">Unconfirmed / unknown</option><option value="in">Inches</option><option value="mm">Millimeters</option><option value="cm">Centimeters</option><option value="m">Meters</option></select><p className="subtle">This changes dimension reporting only. It does not resize or reposition the imported geometry.</p></>}</div>
        <div className="notice"><strong>Fixed connector reference</strong><p>Design interface: 0.500 in diameter × 0.400 in long. POP preserves imported coordinates and scale; confirm file units before checking compatibility.</p></div><div className="inspector-block"><h4>NEXT GEOMETRY STEPS</h4><p className="subtle">Mesh diagnostics, blue-face/marker discovery, connector-axis detection, and connection preview.</p></div></aside>
    </section>
  </main>;
}
