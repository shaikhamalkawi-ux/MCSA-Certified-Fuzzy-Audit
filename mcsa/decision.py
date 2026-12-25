"""Non-prescriptive audit decision support, not plant safety guidance."""
def decision(gate,effect,*,grid_gate=None,mandatory=0):
    if gate not in {'EMPTY','NONEMPTY','UNRESOLVED'}:raise ValueError('unknown gate')
    flags=[]
    if grid_gate=='NONEMPTY' and gate=='EMPTY':flags.append('SPARSE_MISSED_CONFLICT')
    if gate=='EMPTY':
        return {'action':'WITHHOLD_REVIEW','flags':flags+(['SINGLETON_EXCLUSION'] if mandatory>0 else ['CONFLICT_UNLOCALIZED'])}
    if gate=='UNRESOLVED':return {'action':'ABSTAIN_NUMERICAL','flags':flags}
    if effect in {'POSITIVE','NEGATIVE'}:return {'action':'REPORT_CONDITIONAL','flags':flags}
    if effect=='REVERSIBLE':return {'action':'WITHHOLD_DIRECTION','flags':flags}
    if effect=='OUT_OF_SUPPORT':return {'action':'ABSTAIN_SUPPORT','flags':flags}
    return {'action':'ABSTAIN_NUMERICAL','flags':flags}
