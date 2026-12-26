"""From the repository root, invoke with Python and Playwright. Local files only."""
from pathlib import Path
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from threading import Thread
from playwright.sync_api import sync_playwright
from functools import partial
import json, os, sys
docs=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'docs'
read=lambda s: json.loads((docs/(s+'.json')).read_text())
class Fixture(SimpleHTTPRequestHandler):
 def log_message(self,*args): pass
server=ThreadingHTTPServer(('127.0.0.1',0),partial(Fixture,directory=str(docs)))
Thread(target=server.serve_forever,daemon=True).start()
base='http://127.0.0.1:'+str(server.server_port)+'/'
errors=[]
with sync_playwright() as p:
 b=p.chromium.launch(headless=True,executable_path=os.getenv('CHROMIUM'),args=['--no-sandbox'])
 print('Browser',b.version)
 tab=b.new_page(viewport={'width':1350,'height':1050})
 tab.on('pageerror',lambda x:errors.append(str(x)))
 tab.on('response',lambda r:errors.append((r.url,r.status)) if r.status>=400 else None)
 tab.on('request',lambda r:errors.append(('unexpected network',r.url)) if not r.url.startswith(base) else None)
 tab.goto(base+'index.html',wait_until='networkidle')
 tab.locator('a[href="engineering.html"]').first.click()
 tab.wait_for_selector('#windowBox')
 tab.wait_for_load_state('networkidle')
 T=lambda s:tab.locator('#'+s).inner_text()
 S=lambda s,v:tab.locator('#'+s).select_option(str(v))
 C=lambda s:tab.locator('#'+s).click()
 V=lambda s,v:tab.locator('#'+s).fill(v)
 def image(name):
  if os.getenv('MCSA_SCREEN_DIR'):tab.screenshot(path=Path(os.environ['MCSA_SCREEN_DIR'])/(name+'.png'))
 def layout():
  assert tab.evaluate('Array.from(document.querySelectorAll(".prose")).every(el=>el.offsetWidth>=Math.min(innerWidth*0.75,700))')
  assert tab.evaluate('document.documentElement.scrollWidth<=innerWidth')
  assert tab.locator('#windowError').is_hidden() and tab.locator('#err').is_hidden()
 print('Initial',T('interval'),T('verdict'))
 image('desktop')
 assert 'Finite window' in T('type')
 C('moderate');assert 'No inner interval' in T('direction')
 C('zero');C('middle');assert 'supports' in T('verdict')
 V('xi','-1');assert tab.locator('#windowError').is_visible()
 C('zero')
 tab.locator('#followup summary').click()
 for group,a,bounds in [('operating','1,078','531'),('reference','82','41'),('pooled','1,160','572')]:
  S('followGroup',group)
  assert a in T('followRows') and bounds in T('followRows')
 assert '57 contrasts' in T('finiteNotes')
 assert '69 of 71' in T('faceReport') and 'two remaining' in T('faceReport')
 print('Post hoc width note and observed calibrations in all three groups passed.')
 for id,v in [('domain','solar'),('fold','1'),('family','hinge_spline'),('feature','ambient_degC'),('anchor','low'),('step','0.1')]:S(id,v)
 assert 'No binary64' in T('verdict')
 for fit in read('engineering_summary')['cases']:
  for id in ('domain','fold','family'):S(id,fit[id])
  assert str(fit['audit_rows'])+' full rows' in T('caseInfo')
  assert len(tab.locator('#effects tr').all())==2
  if fit['domain']=='hydraulic' and fit['fold']==4 and fit['family']=='affine':
   assert 'Reversible after witness recheck' in T('effects')
  layout()
 print('45 engineering fits, case labels, post hoc transfer, sensitivity and invalid inputs passed.')
 S('feature','module_degC');S('anchor','high');S('step','0.5');C('useP95');C('useMax')
 tab.locator('#screenCheck summary').click()
 for eps,n in zip(('0.05','0.1','0.25'),(178,175,149)):
  S('screenBudget',eps)
  assert str(n)+' / 180' in T('screenCards')
 assert '16 additional' in T('screenNote')
 for fold in (0,1,4):
  for feature in ('poa_W_m2','module_degC'):
   S('pvFold',fold); S('pvFeature',feature)
   assert len(tab.locator('#pvRows tr').all())==5
   assert len(tab.locator('#pvRows tr.opposite').all())==(3 if fold==1 and feature=='module_degC' else 0)
 S('pvFold',1)
 tab.locator('#padCheck summary').click()
 assert '809' in T('padNotes') and '4801' in T('padRows')
 print('Three solver budgets, 30 paired PV contrasts, 5 period counts and sensitivity passed.')
 for sysname,row in read('sampling_exact_summary').items():
  for budget,a in row.items():
   S('sampleSystem',sysname); S('sampleBudget',budget+'%')
   assert f"{a['adaptive']*100:.2f}%" in T('sampleCards')
 S('sampleSystem','all');S('sampleBudget','10%')
 V('N','4');V('m','2');V('k','2');assert '16.6667%' in T('risk')
 V('m','5');assert 'integer' in T('risk')
 V('m','2')
 print('20 sampling comparisons, valid and invalid calculator inputs passed.')
 for width in (1350,785,390,320):
  tab.set_viewport_size({'width':width,'height':900})
  for section in ('followup','fit','pv','sampling'):
   tab.evaluate('id=>document.getElementById(id).scrollIntoView()',section)
   layout()
   if width in (1350,390): image(section+'_'+str(width))
  print('No page overflow at',width,'px')
 print('Errors',errors)
 assert not errors
 b.close()
server.shutdown()
