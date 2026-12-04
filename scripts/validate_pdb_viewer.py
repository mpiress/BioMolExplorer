"""Verify real WebGL rendering and mouse interaction in a local headless browser.

Run with PYTHONPATH=src and the UI environment. No browser download or external
service is needed; use --chrome to select an installed Chromium/Chrome binary.
"""
import argparse,json,time,tempfile,subprocess,base64,shutil
from pathlib import Path
import requests
from PIL import Image
from websockets.sync.client import connect
from biomolexplorer.workspace import WorkspaceStore
from biomolexplorer.pdb_view import StructureViewers
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--chrome',default=shutil.which('google-chrome') or shutil.which('chromium'))
parser.add_argument('--pdb','--structure',dest='pdb',type=Path,default=Path(__file__).resolve().parents[1]/'tests/fixtures/dms/1CRN.pdb')
parser.add_argument('--smiles',help='Validate a generated compound in the shared viewer instead of a structure file.')
parser.add_argument('--screenshot',type=Path,default=Path('/tmp/biomol-pdb-modern.png'))
parser.add_argument('--width',type=int,default=1280,help='viewport width; 390 with --mobile checks a phone')
parser.add_argument('--height',type=int,default=800)
parser.add_argument('--mobile',action='store_true',help='emulate a mobile device (touch, mobile viewport)')
args=parser.parse_args()
# Pointer positions and the inspected region scale with the viewport; at the
# default 1280x800 they are the original fixed coordinates.
def at(x,y):return {'x':round(x*args.width/1280),'y':round(y*args.height/800)}
if not args.chrome:parser.error('Select an installed browser with --chrome.')
with tempfile.TemporaryDirectory(prefix='biomol-webgl-') as tmp:
 store=WorkspaceStore(Path(tmp)/'workspace');token=store.register('Test','test@example.org','viewer-test-password')
 pid=store.create_project(token,'Browser verification')['id'];views=StructureViewers(store)
 if args.smiles:
  name='compound.sdf';key=views.issue_compound(token,pid,args.smiles,'compound')
 else:
  path=store.project_dir(pid)/args.pdb.name;path.write_bytes(args.pdb.read_bytes())
  name=path.name;key=views.issue(token,pid,str(path))
 desktop_url=views.url(key)
 # Flet exposes a WebSocket page URL: exercise its conversion in a real browser.
 page_url=desktop_url.split('/molecular-viewer')[0].replace('http://','ws://')+'/ws'
 url=views.url(key,web=True,page_url=page_url)
 assert url==desktop_url,'Flet WebSocket URL was not converted to HTTP'
 profile=Path(tmp)/'chrome';profile.mkdir()
 error=(Path(tmp)/'chrome.log').open('w')
 proc=subprocess.Popen([args.chrome,'--headless=new','--no-sandbox','--disable-dev-shm-usage','--no-first-run','--disable-background-networking','--use-angle=swiftshader','--enable-unsafe-swiftshader','--remote-debugging-port=0','--user-data-dir='+str(profile),'about:blank'],stdout=error,stderr=error)
 try:
  deadline=time.monotonic()+15
  while not (profile/'DevToolsActivePort').exists():
   if time.monotonic()>deadline:raise RuntimeError('Chrome startup failed')
   time.sleep(.1)
  port=(profile/'DevToolsActivePort').read_text().splitlines()[0]
  targets=requests.get('http://127.0.0.1:'+port+'/json',timeout=5).json();target=next(x for x in targets if x['type']=='page')
  with connect(target['webSocketDebuggerUrl'],max_size=None,open_timeout=5) as ws:
   count=0;events=[]
   def command(method,params={}):
    global count
    count+=1;ws.send(json.dumps({'id':count,'method':method,'params':params}))
    while True:
     message=json.loads(ws.recv())
     if message.get('id')==count:
      if 'error' in message:raise RuntimeError(message['error'])
      return message.get('result',{})
     events.append(message)
   def evaluate(expression):
    data=command('Runtime.evaluate',{'expression':expression,'returnByValue':True,'awaitPromise':True})
    if 'exceptionDetails' in data:raise RuntimeError(data['exceptionDetails'])
    return data.get('result',{}).get('value')
   command('Page.enable');command('Runtime.enable');command('Network.enable')
   command('Emulation.setDeviceMetricsOverride',{'width':args.width,'height':args.height,'deviceScaleFactor':1,'mobile':args.mobile})
   command('Page.navigate',{'url':url})
   deadline=time.monotonic()+20
   while evaluate('document.body && document.body.dataset.ready')!='true':
    if evaluate('document.body && document.body.dataset.ready')=='error' or time.monotonic()>deadline:
     raise RuntimeError(evaluate('document.body.innerText'))
    time.sleep(.1)
   first=evaluate('biomolViewer.getView()')
   command('Input.dispatchMouseEvent',{'type':'mousePressed',**at(800,400),'button':'left','clickCount':1})
   command('Input.dispatchMouseEvent',{'type':'mouseMoved',**at(945,460),'button':'left','buttons':1})
   command('Input.dispatchMouseEvent',{'type':'mouseReleased',**at(945,460),'button':'left','clickCount':1})
   time.sleep(.2);rotated=evaluate('biomolViewer.getView()');assert first!=rotated,'Rotation failed'
   command('Input.dispatchMouseEvent',{'type':'mouseWheel',**at(800,400),'deltaX':0,'deltaY':-240})
   time.sleep(.2);zoomed=evaluate('biomolViewer.getView()');assert rotated!=zoomed,'Zoom failed'
   representations=('sticks','spheres','lines') if args.smiles else ('sticks','spheres','lines','cartoon')
   for value in representations:
    evaluate(f'document.getElementById("representation").value="{value}";document.getElementById("representation").dispatchEvent(new Event("change"));true')
    if args.smiles:
     styles=evaluate('biomolViewer.getModel().selectedAtoms({}).map(atom => Object.keys(atom.style))')
     expected={'sticks':'stick','spheres':'sphere','lines':'line'}[value]
     assert all(expected in style for style in styles),'Compound representation did not change'
   if args.smiles:
    evaluate('document.getElementById("representation").value="sticks";document.getElementById("representation").dispatchEvent(new Event("change"));true')
    assert evaluate('!document.getElementById("conformer").hidden'),'Conformer provenance missing'
   evaluate('document.getElementById("center").click();true')
   downloads=Path(tmp)/'downloads';downloads.mkdir()
   command('Browser.setDownloadBehavior',{'behavior':'allow','downloadPath':str(downloads)})
   evaluate('document.getElementById("snapshot").click();true')
   deadline=time.monotonic()+5
   snapshot=downloads/(Path(name).stem+'.png')
   while not snapshot.exists():
    if time.monotonic()>deadline:raise RuntimeError('PNG export failed')
    time.sleep(.1)
   assert snapshot.read_bytes().startswith(b'\x89PNG'),'Invalid PNG export'
   if not args.smiles and args.pdb.suffix.lower()=='.pdbqt':
    first_model=[]
    for line in args.pdb.read_text().splitlines():
     if line.startswith('ENDMDL'):break
     if line.startswith(('ATOM  ','HETATM')):first_model.append(line)
    assert evaluate('biomolViewer.getModel().selectedAtoms({}).length')==len(first_model),'PDBQT atoms lost at torsion boundaries'
   # Save an actual rendered frame for visual inspection.
   time.sleep(.4)
   shot=command('Page.captureScreenshot',{'format':'png'})
   args.screenshot.write_bytes(base64.b64decode(shot['data']))
   # A ready WebGL canvas can still contain no visible geometry (for example,
   # when a ligand is incorrectly assigned the polymer cartoon style).
   image=Image.open(args.screenshot).convert('RGB')
   corner=at(420,120);end=at(1200,650);pixels=image.crop((corner['x'],corner['y'],end['x'],end['y'])).tobytes()
   colored=sum(max(pixel)>45 for pixel in zip(pixels[0::3],pixels[1::3],pixels[2::3]))
   assert colored>100,'No molecular geometry visible in the rendered scene'
   requests_seen=[event['params']['request']['url'] for event in events if event.get('method')=='Network.requestWillBeSent']
   external=[request for request in requests_seen if request.startswith(('http://','https://')) and not request.startswith(url.split('/molecular-viewer')[0])]
   assert not external,external
   errors=[event['params'] for event in events if event.get('method')=='Runtime.exceptionThrown']
   assert not errors,errors
   print(json.dumps({'websocket_url_converted':True,'rendered':True,'atoms':evaluate('biomolViewer.getModel().selectedAtoms({}).length'),'mouse_rotation':first!=rotated,'wheel_zoom':rotated!=zoomed,'representations':len(representations),'png_export':True,'external_requests':len(external),'javascript_errors':len(errors),'screenshot':str(args.screenshot)}))
 finally:
  proc.terminate();proc.wait(timeout=15);error.close();views.close()
