"""Optional local browser regression check. Install Playwright and Chromium, then run this file."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import os
base=Path(__file__).resolve().parent.parent/'docs'
with sync_playwright() as pw:
    b=pw.chromium.launch(executable_path=os.getenv('CHROMIUM'),headless=True,args=['--disable-dev-shm-usage','--no-sandbox'])
    page=b.new_page(viewport={'width':1340,'height':1040})
    errors=[]
    page.on("pageerror",lambda e:errors.append(str(e)))
    page.route('**/*',lambda route: route.fulfill(path=str(base/(route.request.url.split('/')[-1] or 'index.html'))))
    page.goto('http://localhost/',wait_until='networkidle')
    page.locator('a[href="engineering.html"]').click()
    page.wait_for_load_state('networkidle')
    page.wait_for_selector('#windowBox:not([hidden])',timeout=7000)
    def check():
        assert page.locator('#windowError').is_hidden(),page.locator('#windowError').inner_text()
        assert page.locator('#err').is_hidden(),page.locator('#err').inner_text()
        assert page.locator('#pvRows tr').count()==5
        assert page.locator('#gates tr').count()==2
        assert page.locator('#effects tr').count()==2
        assert page.evaluate('document.documentElement.scrollWidth<=window.innerWidth')
    check()
    if os.getenv('MCSA_SCREEN_DIR'): page.screenshot(path=os.getenv('MCSA_SCREEN_DIR')+'/c14_ui.png')
    print("Local browser:",b.version)
    assert 'Post hoc exact recheck.' in page.locator('#fit').inner_text()
    page.locator('#padCheck summary').click()
    assert '4801' in page.locator('#padRows').inner_text()
    assert '809' in page.locator('#padNotes').inner_text()
    print('Initial view' ,page.locator('#interval').inner_text(),page.locator('#aggregate').inner_text())
    assert page.locator('#pvRows tr.opposite').count()==3
    assert page.locator('#verdict.valid').count()==1
    page.locator('#moderate').click()
    print('0.01 uncertainty:',page.locator('#direction').inner_text())
    assert page.locator('#middle').is_disabled()
    page.locator('#small').click()
    page.locator('#middle').click()
    assert page.locator('#verdict.valid').count()==1
    page.locator('#xi').fill('-1')
    assert page.locator('#windowError').is_visible()
    page.locator('#zero').click()
    page.locator('#useP95').click()
    assert page.locator('#verdict.valid').count()==0
    page.locator('#pvFeature').select_option('poa_W_m2')
    assert page.locator('#pvRows tr.opposite').count()==0
    page.locator('#pvFold').select_option('4')
    page.locator('#N').fill('4')
    page.locator('#m').fill('2')
    page.locator('#k').fill('2')
    assert '16.666' in page.locator('#risk').inner_text()
    for d in ('hydraulic','solar','battery'):
        page.locator('#domain').select_option(d)
        for f in ('0','1','4'):
            page.locator('#fold').select_option(f)
            for model in ['affine','quadratic','rbf','tsk','hinge_spline']:
                page.locator('#family').select_option(model)
                check()
        page.locator('#anchor').select_option('high')
        page.locator('#step').select_option('0.5')
        check()
    page.set_viewport_size({'width':370,'height':840})
    page.evaluate('window.scrollTo(0,0)')
    check()
    if os.getenv('MCSA_SCREEN_DIR'): page.screenshot(path=os.getenv('MCSA_SCREEN_DIR')+'/c14_small.png')
    print('45 system / fold / model combinations, response sensitivity controls, matched PV checks, post hoc caveat, sampling risk and mobile width verified.')
    print('Browser errors',errors)
    assert not errors
    b.close()
