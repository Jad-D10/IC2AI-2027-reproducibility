import numpy as np

LAWS = {"ABS-H":"ABS-23", "ABS-R":"ABS-23", "SMC-H":"SMC-23-print",
        "SMC-R":"SMC-23-print", "SMC-Hc":"SMC-23-cancel", "SMC-Rc":"SMC-23-cancel"}


class Historical:
    corrected = True

    def __init__(self, tune, source, handbox=False):
        self.t, self.k, self.handbox = tune, source, handbox

    def base(self, role):
        return self.hand(role) if self.handbox else self.t.base[LAWS[role]]

    def hand(self, role):
        return self.k.hand(LAWS[role])

    def run(self, sc, role, g, delay):
        return self.t.run(sc, LAWS[role], "RLS", gamma=.01, g=np.asarray(g), exact=1,
                          delay=delay, init=1., shape=0, trace=True)
