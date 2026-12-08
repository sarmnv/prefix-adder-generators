"""Analytical prefix-network generators."""

from prefixgen.gen.analytical.c2 import C2Generator
from prefixgen.gen.analytical.gtbk import GeneralizedTBKWalkGenerator, GTBKLinGenerator
from prefixgen.gen.analytical.h4 import H4Generator
from prefixgen.gen.analytical.hub_chain import HubNetGenerator, HubNetSweepGenerator
from prefixgen.gen.analytical.lin_dp import LinDPGenerator
from prefixgen.gen.analytical.lin_shih import LinShihGenerator
from prefixgen.gen.analytical.lin_shih_walk import LinShihWalkGenerator
from prefixgen.gen.analytical.lyd import LYDGenerator
from prefixgen.gen.analytical.roy import RoyGenerator
from prefixgen.gen.analytical.segmented import SegmentedGenerator
from prefixgen.gen.analytical.sheeran_parberry import SheeranParberryGenerator
from prefixgen.gen.analytical.snir import SnirGenerator
from prefixgen.gen.analytical.span_bounded import SpanBoundedGenerator
from prefixgen.gen.analytical.sparse import (
    SparseReinforcedGenerator,
    SparseReinforcedSweepGenerator,
    SparseSklanskyGenerator,
    SparseSklanskySweepGenerator,
)
from prefixgen.gen.analytical.tail import TailBurstGenerator, TailFanoutGenerator, TailJumpGenerator
from prefixgen.gen.analytical.tbkp import TruncatedBKPrunedGenerator
from prefixgen.gen.analytical.we4 import WE4Generator
from prefixgen.gen.analytical.zhu import ZhuGenerator
from prefixgen.gen.analytical.zimmermann import ZimmermannGenerator
from prefixgen.gen.registry import register

# Register analytical generators.
register(C2Generator())
register(H4Generator())
register(HubNetGenerator())
register(HubNetSweepGenerator())
register(WE4Generator())
register(LinDPGenerator())
register(LinShihGenerator())
register(LinShihWalkGenerator())
register(LYDGenerator())
register(RoyGenerator())
register(GeneralizedTBKWalkGenerator())
register(GTBKLinGenerator())
register(SegmentedGenerator())
register(SheeranParberryGenerator())
register(SparseSklanskyGenerator())
register(SparseSklanskySweepGenerator())
register(SparseReinforcedGenerator())
register(SparseReinforcedSweepGenerator())
register(SnirGenerator())
register(SpanBoundedGenerator())
register(TailBurstGenerator())
register(TailFanoutGenerator())
register(TailJumpGenerator())
register(TruncatedBKPrunedGenerator())
register(ZhuGenerator())
register(ZimmermannGenerator())
