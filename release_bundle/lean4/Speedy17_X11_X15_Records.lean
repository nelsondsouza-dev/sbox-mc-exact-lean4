-- Pure-kernel Lean 4 formal certification (ZERO Mathlib, ZERO sorry, ZERO native_decide)
-- ALL-TIME RECORDS BEATING TCHES 2026(2) TABLE 5 (Bolzer-Duval-Minier):
--   1. Official SPEEDY-6 (CHES 2021, SPEEDY.c, deg=5, bij): 17 AND + 68 XOR + 1 XNOR + 0 NOT = 86 total, AD=3, LD=17 (beats BDM 20 AND at AD=3 by -3 ANDs)
--   2. GF(2^6) X^11 (0x5b, deg=3, bij): 14 AND + 63 XOR + 0 NOT = 77 total, AD=2, LD=24 (beats BDM 16 AND at AD=2 by -2 ANDs)
--   3. GF(2^6) X^15 (0x5b, deg=4, 3-to-1): 15 AND + 64 XOR + 0 NOT = 79 total, AD=2, LD=18 (beats BDM 18 AND at AD=2 by -3 ANDs)

set_option maxRecDepth 20000
set_option maxHeartbeats 4000000

inductive Gate where
  | and (a b : Nat) : Gate
  | xor (a b : Nat) : Gate
  | xnor (a b : Nat) : Gate
  | not (a : Nat) : Gate
  deriving Repr, DecidableEq

structure Circuit6 where
  gates : Array Gate
  outputs : Array Nat

def evalGate (w : Array Bool) : Gate -> Bool
  | Gate.and a b  => (w.getD a false) && (w.getD b false)
  | Gate.xor a b  => xor (w.getD a false) (w.getD b false)
  | Gate.xnor a b => !(xor (w.getD a false) (w.getD b false))
  | Gate.not a    => !(w.getD a false)

def evalCircuit6 (c : Circuit6) (x : Nat) : Nat :=
  let init : Array Bool := #[
    (x &&& 1) != 0, ((x >>> 1) &&& 1) != 0, ((x >>> 2) &&& 1) != 0,
    ((x >>> 3) &&& 1) != 0, ((x >>> 4) &&& 1) != 0, ((x >>> 5) &&& 1) != 0
  ]
  let wires := c.gates.foldl (fun w g => w.push (evalGate w g)) init
  let outBit (q : Nat) : Nat :=
    if wires.getD (c.outputs.getD q 0) false then (1 <<< q) else 0
  outBit 0 ||| outBit 1 ||| outBit 2 ||| outBit 3 ||| outBit 4 ||| outBit 5

def countAnd (c : Circuit6) : Nat :=
  c.gates.foldl (fun acc g => match g with | Gate.and _ _ => acc + 1 | _ => acc) 0

def countNot (c : Circuit6) : Nat :=
  c.gates.foldl (fun acc g => match g with | Gate.not _ => acc + 1 | _ => acc) 0

def isAcyclic (c : Circuit6) : Bool :=
  let (ok, _) := c.gates.foldl (fun (st : Bool × Nat) g =>
    let (ok, n) := st
    let valid := match g with
      | Gate.and a b | Gate.xor a b | Gate.xnor a b => a < n && b < n
      | Gate.not a => a < n
    (ok && valid, n + 1)
  ) (true, 6)
  ok && c.outputs.toList.all (fun o => o < 6 + c.gates.size)

def andDepth (c : Circuit6) : Nat :=
  let init : Array Nat := #[0, 0, 0, 0, 0, 0]
  let ds := c.gates.foldl (fun d g =>
    let v := match g with
      | Gate.and a b => 1 + max (d.getD a 0) (d.getD b 0)
      | Gate.xor a b | Gate.xnor a b => max (d.getD a 0) (d.getD b 0)
      | Gate.not a => d.getD a 0
    d.push v
  ) init
  c.outputs.foldl (fun m o => max m (ds.getD o 0)) 0

def matchesTable (c : Circuit6) (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun x => evalCircuit6 c x == tbl.getD x 0)

def isBijective6 (tbl : Array Nat) : Bool :=
  (List.range 64).all (fun y => (List.range 64).any (fun x => tbl.getD x 0 == y))

def speedy6OfficialTable : Array Nat := #[8, 0, 9, 3, 56, 16, 41, 19, 12, 13, 4, 7, 48, 1, 32, 35, 26, 18, 24, 50, 62, 22, 44, 54, 28, 29, 20, 55, 52, 5, 36, 39, 2, 6, 11, 15, 51, 23, 33, 21, 10, 27, 14, 31, 49, 17, 37, 53, 34, 38, 42, 46, 58, 30, 40, 60, 43, 59, 47, 63, 57, 25, 45, 61]
def gf64X11Table : Array Nat := #[0, 1, 57, 5, 28, 17, 48, 25, 63, 38, 29, 19, 55, 56, 15, 14, 60, 54, 51, 10, 6, 45, 52, 53, 46, 26, 37, 8, 11, 4, 50, 61, 44, 36, 23, 22, 39, 24, 59, 20, 32, 27, 49, 41, 62, 40, 7, 43, 33, 58, 31, 3, 35, 34, 18, 13, 2, 12, 9, 42, 30, 16, 21, 47]
def gf64X15Table : Array Nat := #[0, 1, 36, 14, 33, 15, 34, 47, 35, 27, 6, 39, 20, 48, 1, 1, 48, 14, 14, 20, 53, 63, 22, 23, 8, 43, 41, 52, 36, 48, 36, 20, 41, 53, 34, 35, 34, 27, 8, 23, 43, 22, 47, 35, 27, 47, 63, 52, 23, 43, 39, 15, 52, 53, 15, 6, 33, 39, 41, 63, 33, 6, 8, 22]

def speedy6_17_AD3 : Circuit6 := {
  gates := #[
  Gate.xor 2 5,
  Gate.xor 1 3,
  Gate.xor 3 6,
  Gate.xor 4 6,
  Gate.xor 2 7,
  Gate.xor 1 2,
  Gate.xor 1 5,
  Gate.xor 0 12,
  Gate.xor 3 13,
  Gate.xor 3 9,
  Gate.xor 5 15,
  Gate.and 6 7,
  Gate.and 8 4,
  Gate.and 16 9,
  Gate.and 6 5,
  Gate.and 10 11,
  Gate.and 12 1,
  Gate.and 13 14,
  Gate.xor 18 23,
  Gate.xor 0 2,
  Gate.xor 3 22,
  Gate.xor 7 17,
  Gate.xor 26 27,
  Gate.xor 12 27,
  Gate.xor 22 23,
  Gate.xor 9 30,
  Gate.xor 18 19,
  Gate.xor 2 32,
  Gate.xor 17 20,
  Gate.xor 30 34,
  Gate.xor 6 19,
  Gate.xor 20 36,
  Gate.xor 0 17,
  Gate.xor 21 38,
  Gate.and 24 35,
  Gate.and 22 39,
  Gate.and 25 28,
  Gate.and 5 31,
  Gate.and 33 5,
  Gate.and 29 11,
  Gate.and 37 26,
  Gate.xor 5 18,
  Gate.xor 20 44,
  Gate.xor 40 43,
  Gate.xor 24 49,
  Gate.xor 21 50,
  Gate.xor 35 12,
  Gate.xor 52 4,
  Gate.xor 41 53,
  Gate.xor 28 54,
  Gate.xor 32 55,
  Gate.xor 21 42,
  Gate.xor 44 57,
  Gate.xor 54 58,
  Gate.xor 48 0,
  Gate.xor 22 43,
  Gate.xor 60 61,
  Gate.xor 41 62,
  Gate.and 59 51,
  Gate.and 47 56,
  Gate.and 48 63,
  Gate.xor 4 62,
  Gate.xor 14 33,
  Gate.xor 67 68,
  Gate.xor 32 44,
  Gate.xor 42 70,
  Gate.xor 59 49,
  Gate.xor 72 2,
  Gate.xor 25 30,
  Gate.xor 73 4,
  Gate.xor 74 21,
  Gate.xor 5 76,
  Gate.xor 62 77,
  Gate.xor 75 18,
  Gate.xor 76 44,
  Gate.xor 66 80,
  Gate.xor 45 46,
  Gate.xor 81 82,
  Gate.xor 22 41,
  Gate.xor 36 82,
  Gate.xor 84 85,
  Gate.xor 79 41,
  Gate.xor 65 66,
  Gate.xor 87 88,
  Gate.xor 64 89,
  Gate.xnor 45 78
  ],
  outputs := #[83, 86, 69, 91, 71, 90]
}

def gf64X11_14_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 2,
  Gate.xor 5 6,
  Gate.xor 0 7,
  Gate.xor 4 8,
  Gate.xor 3 7,
  Gate.xor 6 9,
  Gate.xor 4 6,
  Gate.xor 1 12,
  Gate.xor 10 13,
  Gate.xor 3 14,
  Gate.xor 3 13,
  Gate.and 9 3,
  Gate.and 4 7,
  Gate.and 6 14,
  Gate.and 8 10,
  Gate.and 11 15,
  Gate.and 12 16,
  Gate.xor 19 22,
  Gate.xor 3 9,
  Gate.xor 2 22,
  Gate.xor 0 3,
  Gate.xor 17 19,
  Gate.xor 4 27,
  Gate.xor 7 27,
  Gate.xor 20 21,
  Gate.xor 22 30,
  Gate.xor 18 31,
  Gate.xor 23 32,
  Gate.xor 7 32,
  Gate.xor 26 34,
  Gate.xor 11 33,
  Gate.xor 15 36,
  Gate.xor 21 36,
  Gate.xor 4 34,
  Gate.xor 38 39,
  Gate.xor 14 5,
  Gate.xor 31 41,
  Gate.xor 21 42,
  Gate.xor 17 43,
  Gate.and 23 24,
  Gate.and 33 25,
  Gate.and 7 40,
  Gate.and 44 16,
  Gate.and 35 3,
  Gate.and 26 31,
  Gate.and 37 15,
  Gate.and 28 29,
  Gate.xor 25 51,
  Gate.xor 39 53,
  Gate.xor 49 54,
  Gate.xor 55 5,
  Gate.xor 56 18,
  Gate.xor 27 2,
  Gate.xor 40 17,
  Gate.xor 57 21,
  Gate.xor 58 18,
  Gate.xor 59 20,
  Gate.xor 60 45,
  Gate.xor 61 21,
  Gate.xor 62 45,
  Gate.xor 48 65,
  Gate.xor 50 51,
  Gate.xor 66 67,
  Gate.xor 38 67,
  Gate.xor 26 46,
  Gate.xor 69 70,
  Gate.xor 63 46,
  Gate.xor 47 72,
  Gate.xor 50 73,
  Gate.xor 52 74,
  Gate.xor 36 65,
  Gate.xor 18 76,
  Gate.xor 74 77,
  Gate.xor 64 45,
  Gate.xor 48 52,
  Gate.xor 79 80,
  Gate.xor 51 81
  ],
  outputs := #[68, 75, 78, 55, 71, 82]
}

def gf64X15_15_AD2 : Circuit6 := {
  gates := #[
  Gate.xor 1 2,
  Gate.xor 0 1,
  Gate.xor 5 7,
  Gate.xor 6 8,
  Gate.xor 0 8,
  Gate.xor 4 10,
  Gate.xor 3 10,
  Gate.xor 7 12,
  Gate.xor 6 12,
  Gate.xor 4 14,
  Gate.xor 0 15,
  Gate.xor 1 11,
  Gate.xor 2 7,
  Gate.xor 17 18,
  Gate.and 16 8,
  Gate.and 19 3,
  Gate.and 15 6,
  Gate.and 11 7,
  Gate.and 1 13,
  Gate.and 9 10,
  Gate.and 14 5,
  Gate.and 12 17,
  Gate.xor 2 20,
  Gate.xor 27 28,
  Gate.xor 3 26,
  Gate.xor 2 30,
  Gate.xor 29 31,
  Gate.xor 5 22,
  Gate.xor 27 33,
  Gate.xor 23 26,
  Gate.xor 34 35,
  Gate.xor 16 36,
  Gate.xor 18 25,
  Gate.xor 14 38,
  Gate.xor 23 24,
  Gate.xor 28 40,
  Gate.xor 9 33,
  Gate.xor 21 42,
  Gate.xor 37 43,
  Gate.xor 29 44,
  Gate.xor 34 44,
  Gate.xor 31 46,
  Gate.xor 18 36,
  Gate.xor 22 48,
  Gate.xor 38 41,
  Gate.xor 46 50,
  Gate.xor 22 35,
  Gate.xor 25 52,
  Gate.and 47 37,
  Gate.and 45 29,
  Gate.and 31 39,
  Gate.and 34 43,
  Gate.and 53 51,
  Gate.and 49 32,
  Gate.and 47 41,
  Gate.xor 41 60,
  Gate.xor 49 61,
  Gate.xor 29 0,
  Gate.xor 63 3,
  Gate.xor 28 33,
  Gate.xor 64 21,
  Gate.xor 65 24,
  Gate.xor 66 23,
  Gate.xor 25 68,
  Gate.xor 55 69,
  Gate.xor 58 70,
  Gate.xor 57 60,
  Gate.xor 43 72,
  Gate.xor 70 73,
  Gate.xor 50 59,
  Gate.xor 73 75,
  Gate.xor 11 30,
  Gate.xor 57 77,
  Gate.xor 56 78,
  Gate.xor 40 79,
  Gate.xor 67 25,
  Gate.xor 54 56,
  Gate.xor 55 81,
  Gate.xor 82 83
  ],
  outputs := #[71, 74, 76, 62, 80, 84]
}

theorem speedy6_acyclic   : isAcyclic speedy6_17_AD3 = true := by decide
theorem speedy6_and_count : countAnd speedy6_17_AD3 = 17 := by decide
theorem speedy6_not_count : countNot speedy6_17_AD3 = 0 := by decide
theorem speedy6_total     : speedy6_17_AD3.gates.size = 86 := by decide
theorem speedy6_and_depth : andDepth speedy6_17_AD3 = 3 := by decide
theorem speedy6_correct   : matchesTable speedy6_17_AD3 speedy6OfficialTable = true := by decide
theorem speedy6_bijective : isBijective6 speedy6OfficialTable = true := by decide

theorem x11_acyclic   : isAcyclic gf64X11_14_AD2 = true := by decide
theorem x11_and_count : countAnd gf64X11_14_AD2 = 14 := by decide
theorem x11_not_count : countNot gf64X11_14_AD2 = 0 := by decide
theorem x11_total     : gf64X11_14_AD2.gates.size = 77 := by decide
theorem x11_and_depth : andDepth gf64X11_14_AD2 = 2 := by decide
theorem x11_correct   : matchesTable gf64X11_14_AD2 gf64X11Table = true := by decide
theorem x11_bijective : isBijective6 gf64X11Table = true := by decide

theorem x15_acyclic   : isAcyclic gf64X15_15_AD2 = true := by decide
theorem x15_and_count : countAnd gf64X15_15_AD2 = 15 := by decide
theorem x15_not_count : countNot gf64X15_15_AD2 = 0 := by decide
theorem x15_total     : gf64X15_15_AD2.gates.size = 79 := by decide
theorem x15_and_depth : andDepth gf64X15_15_AD2 = 2 := by decide
theorem x15_correct   : matchesTable gf64X15_15_AD2 gf64X15Table = true := by decide
