# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# Copyright (c) 1993-2020 C.B. Barber.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Qhull's structs as the C headers lay them out, which a C program reads too: libqhull_r.h, merge_r.h, mem_r.h and
stat_r.h say what each field is for."""
from std.collections import Array
from std.sys import CompilationTarget

from qhull_abi_layout.common import ZEND, ZTYPEend, qh_DUPLICATEridge, qh_MERGEridge, qh_PRINTEND
from refs import CBool, Ref, Set

comptime JumpBuffer = Array[UInt32, 48] if CompilationTarget.is_macos() else Array[
    UInt64, 25 if CompilationTarget.is_x86() else 39
]
"""A jmp_buf, which only the C side fills."""


struct Facet:
    """A facet of the hull (facetT)."""
    comptime TRICOPLANAR = 9
    comptime NEWFACET = 10
    comptime VISIBLE = 11
    comptime TOPORIENT = 12
    comptime SIMPLICIAL = 13
    comptime SEEN = 14
    comptime SEEN2 = 15
    comptime FLIPPED = 16
    comptime UPPERDELAUNAY = 17
    comptime NOTFURTHEST = 18
    comptime GOOD = 19
    comptime ISAREA = 20
    comptime DUPRIDGE = 21
    comptime MERGERIDGE = 22
    comptime MERGERIDGE2 = 23
    comptime COPLANARHORIZON = 24
    comptime MERGEHORIZON = 25
    comptime CYCLEDONE = 26
    comptime TESTED = 27
    comptime KEEPCENTRUM = 28
    comptime NEWMERGE = 29
    comptime DEGENERATE = 30
    comptime REDUNDANT = 31
    """The bits of the flags."""
    var furthestdist: Float64
    var maxoutside: Float64
    var offset: Float64
    var normal: Ref[Float64]
    var f: Ref[Facet]
    """One field with six names in C: of a visible facet its replacement, of a new one of a merge cycle the next facet of
    the cycle (samecycle), of a horizon facet the last one (newcycle), of a facet of a triangulation the one that owns its
    normal (triowner), or while that is under way the visible one it stands for (trivisible); and see area()."""
    var center: Ref[Float64]
    var previous: Ref[Facet]
    var next: Ref[Facet]
    var vertices: Set[Vertex]
    var ridges: Set[Ridge]
    var neighbors: Set[Facet]
    var outsideset: Set[Float64]
    var coplanarset: Set[Float64]
    var visitid: UInt32
    var id: UInt32
    var flags: UInt32
    """The number of merges in the lowest nine bits, above them the flags."""

    @inline(.always)
    def has(self, flag: Int) -> Bool:
        return self.flags >> UInt32(flag) & 1 != 0

    @inline(.always)
    def area(self) -> ref[MutUntrackedOrigin] Float64:
        """What the field f holds if ISAREA is on."""
        return Ref(to=self.f).of[Float64]()[]

    @inline(.always)
    def nummerge(self) -> UInt32:
        return self.flags & 511

    @inline(.always)
    def set_nummerge(mut self, count: UInt32):
        self.flags = self.flags & ~UInt32(511) | count & 511

    @inline(.always)
    def put(mut self, flag: Int, on: Bool):
        self.flags = self.flags & ~(UInt32(1) << UInt32(flag)) | UInt32(on) << UInt32(flag)


struct Ridge:
    """What two non-simplicial facets share (ridgeT)."""
    comptime SEEN = 0
    comptime TESTED = 1
    comptime NONCONVEX = 2
    comptime MERGEVERTEX = 3
    comptime MERGEVERTEX2 = 4
    comptime SIMPLICIALTOP = 5
    comptime SIMPLICIALBOT = 6
    """The bits of the flags."""
    var vertices: Set[Vertex]
    var top: Ref[Facet]
    var bottom: Ref[Facet]
    var id: UInt32
    var flags: UInt32

    @inline(.always)
    def has(self, flag: Int) -> Bool:
        return self.flags >> UInt32(flag) & 1 != 0

    @inline(.always)
    def put(mut self, flag: Int, on: Bool):
        self.flags = self.flags & ~(UInt32(1) << UInt32(flag)) | UInt32(on) << UInt32(flag)


struct Vertex:
    """A vertex of the hull (vertexT)."""
    comptime SEEN = 0
    comptime SEEN2 = 1
    comptime DELETED = 2
    comptime DELRIDGE = 3
    comptime NEWFACET = 4
    comptime PARTITIONED = 5
    """The bits of the flags."""
    var next: Ref[Vertex]
    var previous: Ref[Vertex]
    var point: Ref[Float64]
    var neighbors: Set[Facet]
    var id: UInt32
    var visitid: UInt32
    var flags: UInt32

    @inline(.always)
    def has(self, flag: Int) -> Bool:
        return self.flags >> UInt32(flag) & 1 != 0

    @inline(.always)
    def put(mut self, flag: Int, on: Bool):
        self.flags = self.flags & ~(UInt32(1) << UInt32(flag)) | UInt32(on) << UInt32(flag)


struct Merge:
    """A merge that is still to do (mergeT)."""
    var angle: Float64
    var distance: Float64
    var facet1: Ref[Facet]
    var facet2: Ref[Facet]
    var vertex1: Ref[Vertex]
    var vertex2: Ref[Vertex]
    var ridge1: Ref[Ridge]
    var ridge2: Ref[Ridge]
    var mergetype: Int32


struct FreeObject:
    """What lies in memory that is given back, and at the start of a buffer: the next one of the list."""
    var next: Ref[FreeObject]


struct QhMem:
    """Qhull's own memory lists (qhmemT)."""
    var BUFsize: Int32
    var BUFinit: Int32
    var TABLEsize: Int32
    var NUMsizes: Int32
    var LASTsize: Int32
    var ALIGNmask: Int32
    var freelists: Ref[Ref[FreeObject]]
    var sizetable: Ref[Int32]
    var indextable: Ref[Int32]
    var curbuffer: Ref[FreeObject]
    var freemem: Ref[UInt8]
    var freesize: Int32
    var tempstack: Set[NoneType]
    var ferr: Ref[NoneType]
    var IStracing: Int32
    var cntquick: Int32
    var cntshort: Int32
    var cntlong: Int32
    var freeshort: Int32
    var freelong: Int32
    var totbuffer: Int32
    var totdropped: Int32
    var totfree: Int32
    var totlong: Int32
    var maxlong: Int32
    var totshort: Int32
    var totunused: Int32
    var cntlarger: Int32
    var totlarger: Int32


struct Statistic:
    """A count or a real number, as the type of the statistic says (intrealT)."""
    var word: UInt64

    @inline(.always)
    def count(self) -> ref[MutUntrackedOrigin] Int32:
        return Ref(to=self).of[Int32]()[]

    @inline(.always)
    def real(self) -> ref[MutUntrackedOrigin] Float64:
        return Ref(to=self).of[Float64]()[]


struct QhStat:
    """What is counted, by the numbers of the statistics (qhstatT)."""
    var stats: Array[Statistic, ZEND]
    var id: Array[UInt8, ZEND + 10]
    var doc: Array[Ref[UInt8], ZEND]
    var count: Array[Int16, ZEND]
    var type: Array[Int8, ZEND]
    var printed: Array[UInt8, ZEND]
    var init: Array[Statistic, Int(ZTYPEend)]
    var next: Int32
    var precision: Int32
    var vridges: Int32
    var tempi: Int32
    var tempr: Float64


struct QhT:
    """All of one run of Qhull (qhT)."""
    var ALLpoints: CBool
    var ALLOWshort: CBool
    var ALLOWwarning: CBool
    var ALLOWwide: CBool
    var ANGLEmerge: CBool
    var APPROXhull: CBool
    var MINoutside: Float64
    var ANNOTATEoutput: CBool
    var ATinfinity: CBool
    var AVOIDold: CBool
    var BESToutside: CBool
    var CDDinput: CBool
    var CDDoutput: CBool
    var CHECKduplicates: CBool
    var CHECKfrequently: CBool
    var premerge_cos: Float64
    var postmerge_cos: Float64
    var DELAUNAY: CBool
    var DOintersections: CBool
    var DROPdim: Int32
    var FLUSHprint: CBool
    var FORCEoutput: CBool
    var GOODpoint: Int32
    var GOODpointp: Ref[Float64]
    var GOODthreshold: CBool
    var GOODvertex: Int32
    var GOODvertexp: Ref[Float64]
    var HALFspace: CBool
    var ISqhullQh: CBool
    var IStracing: Int32
    var KEEParea: Int32
    var KEEPcoplanar: CBool
    var KEEPinside: CBool
    var KEEPmerge: Int32
    var KEEPminArea: Float64
    var MAXcoplanar: Float64
    var MAXwide: Int32
    var MERGEexact: CBool
    var MERGEindependent: CBool
    var MERGING: CBool
    var premerge_centrum: Float64
    var postmerge_centrum: Float64
    var MERGEpinched: CBool
    var MERGEvertices: CBool
    var MINvisible: Float64
    var NOnarrow: CBool
    var NOnearinside: CBool
    var NOpremerge: CBool
    var ONLYgood: CBool
    var ONLYmax: CBool
    var PICKfurthest: CBool
    var POSTmerge: CBool
    var PREmerge: CBool
    var PRINTcentrums: CBool
    var PRINTcoplanar: CBool
    var PRINTdim: Int32
    var PRINTdots: CBool
    var PRINTgood: CBool
    var PRINTinner: CBool
    var PRINTneighbors: CBool
    var PRINTnoplanes: CBool
    var PRINToptions1st: CBool
    var PRINTouter: CBool
    var PRINTprecision: CBool
    var PRINTout: Array[Int32, Int(qh_PRINTEND)]
    var PRINTridges: CBool
    var PRINTspheres: CBool
    var PRINTstatistics: CBool
    var PRINTsummary: CBool
    var PRINTtransparent: CBool
    var PROJECTdelaunay: CBool
    var PROJECTinput: Int32
    var RANDOMdist: CBool
    var RANDOMfactor: Float64
    var RANDOMa: Float64
    var RANDOMb: Float64
    var RANDOMoutside: CBool
    var REPORTfreq: Int32
    var REPORTfreq2: Int32
    var RERUN: Int32
    var ROTATErandom: Int32
    var SCALEinput: CBool
    var SCALElast: CBool
    var SETroundoff: CBool
    var SKIPcheckmax: CBool
    var SKIPconvex: CBool
    var SPLITthresholds: CBool
    var STOPadd: Int32
    var STOPcone: Int32
    var STOPpoint: Int32
    var TESTpoints: Int32
    var TESTvneighbors: CBool
    var TRACElevel: Int32
    var TRACElastrun: Int32
    var TRACEpoint: Int32
    var TRACEdist: Float64
    var TRACEmerge: Int32
    var TRIangulate: CBool
    var TRInormals: CBool
    var UPPERdelaunay: CBool
    var USEstdout: CBool
    var VERIFYoutput: CBool
    var VIRTUALmemory: CBool
    var VORONOI: CBool
    var AREAfactor: Float64
    var DOcheckmax: CBool
    var feasible_string: Ref[UInt8]
    var feasible_point: Ref[Float64]
    var GETarea: CBool
    var KEEPnearinside: CBool
    var hull_dim: Int32
    var input_dim: Int32
    var num_points: Int32
    var first_point: Ref[Float64]
    var POINTSmalloc: CBool
    var input_points: Ref[Float64]
    var input_malloc: CBool
    var qhull_command: Array[UInt8, 256]
    var qhull_commandsiz2: Int32
    var rbox_command: Array[UInt8, 256]
    var qhull_options: Array[UInt8, 512]
    var qhull_optionlen: Int32
    var qhull_optionsiz: Int32
    var qhull_optionsiz2: Int32
    var run_id: Int32
    var VERTEXneighbors: CBool
    var ZEROcentrum: CBool
    var upper_threshold: Ref[Float64]
    var lower_threshold: Ref[Float64]
    var upper_bound: Ref[Float64]
    var lower_bound: Ref[Float64]
    var ANGLEround: Float64
    var centrum_radius: Float64
    var cos_max: Float64
    var DISTround: Float64
    var MAXabs_coord: Float64
    var MAXlastcoord: Float64
    var MAXoutside: Float64
    var MAXsumcoord: Float64
    var MAXwidth: Float64
    var MINdenom_1: Float64
    var MINdenom: Float64
    var MINdenom_1_2: Float64
    var MINdenom_2: Float64
    var MINlastcoord: Float64
    var NEARzero: Ref[Float64]
    var NEARinside: Float64
    var ONEmerge: Float64
    var outside_err: Float64
    var WIDEfacet: Float64
    var NARROWhull: CBool
    var qhull: Array[UInt8, 6]
    var errexit: JumpBuffer
    var jmpXtra: Array[UInt8, 40]
    var restartexit: JumpBuffer
    var jmpXtra2: Array[UInt8, 40]
    var fin: Ref[NoneType]
    var fout: Ref[NoneType]
    var ferr: Ref[NoneType]
    var interior_point: Ref[Float64]
    var normal_size: Int32
    var center_size: Int32
    var TEMPsize: Int32
    var facet_list: Ref[Facet]
    var facet_tail: Ref[Facet]
    var facet_next: Ref[Facet]
    var newfacet_list: Ref[Facet]
    var visible_list: Ref[Facet]
    var num_visible: Int32
    var tracefacet_id: UInt32
    var tracefacet: Ref[Facet]
    var traceridge_id: UInt32
    var traceridge: Ref[Ridge]
    var tracevertex_id: UInt32
    var tracevertex: Ref[Vertex]
    var vertex_list: Ref[Vertex]
    var vertex_tail: Ref[Vertex]
    var newvertex_list: Ref[Vertex]
    var num_facets: Int32
    var num_vertices: Int32
    var num_outside: Int32
    var num_good: Int32
    var facet_id: UInt32
    var ridge_id: UInt32
    var vertex_id: UInt32
    var first_newfacet: UInt32
    var hulltime: UInt64
    var ALLOWrestart: CBool
    var build_cnt: Int32
    var CENTERtype: Int32
    var furthest_id: Int32
    var last_errcode: Int32
    var GOODclosest: Ref[Facet]
    var coplanar_apex: Ref[Float64]
    var hasAreaVolume: CBool
    var hasTriangulation: CBool
    var isRenameVertex: CBool
    var JOGGLEmax: Float64
    var maxoutdone: CBool
    var max_outside: Float64
    var max_vertex: Float64
    var min_vertex: Float64
    var NEWfacets: CBool
    var NEWtentative: CBool
    var findbestnew: CBool
    var findbest_notsharp: CBool
    var NOerrexit: CBool
    var PRINTcradius: Float64
    var PRINTradius: Float64
    var POSTmerging: CBool
    var printoutvar: Int32
    var printoutnum: Int32
    var repart_facetid: UInt32
    var retry_addpoint: Int32
    var QHULLfinished: CBool
    var totarea: Float64
    var totvol: Float64
    var visit_id: UInt32
    var vertex_visit: UInt32
    var WAScoplanar: CBool
    var ZEROall_ok: CBool
    var facet_mergeset: Set[Merge]
    var degen_mergeset: Set[Merge]
    var vertex_mergeset: Set[Merge]
    var hash_table: Set[Facet]
    var other_points: Set[Float64]
    var del_vertices: Set[Vertex]
    var gm_matrix: Ref[Float64]
    var gm_row: Ref[Ref[Float64]]
    var line: Ref[UInt8]
    var maxline: Int32
    var half_space: Ref[Float64]
    var temp_malloc: Ref[Float64]
    var ERREXITcalled: CBool
    var firstcentrum: CBool
    var old_randomdist: CBool
    var coplanarfacetset: Set[Facet]
    var last_low: Float64
    var last_high: Float64
    var last_newhigh: Float64
    var lastcpu: Float64
    var lastfacets: Int32
    var lastmerges: Int32
    var lastplanes: Int32
    var lastdist: Int32
    var lastreport: UInt32
    var mergereport: Int32
    var old_tempstack: Set[NoneType]
    var ridgeoutnum: Int32
    var last_random: Int32
    var rbox_errexit: JumpBuffer
    var jmpXtra3: Array[UInt8, 40]
    var rbox_isinteger: Int32
    var rbox_out_offset: Float64
    var cpp_object: Ref[NoneType]
    var cpp_other: Ref[NoneType]
    var cpp_user: Ref[NoneType]
    var qhmem: QhMem
    var qhstat: QhStat


comptime MERGE_RIDGE = Ref[Facet](qh_MERGEridge)
"""In the place of a neighbor: the ridge to it is to be merged."""
comptime DUPLICATE_RIDGE = Ref[Facet](qh_DUPLICATEridge)
"""In the place of a neighbor: more than two facets share the ridge."""
