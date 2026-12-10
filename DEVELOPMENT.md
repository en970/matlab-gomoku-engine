# Development log

How the engine got from a one-ply greedy player to its current form, including what did not work.
Every claim here comes from a logged run.

## Ground rules used throughout

- **No result without a run.** Strength claims come only from games or test suites actually played.
- **Paired openings.** Two strong engines that never randomise mostly win or lose on who moves first.
  Comparisons therefore play each opening twice with swapped colours and count *pair sweeps*: openings
  where one side wins both games.
- **Noise floor first.** Before trusting a difference, the same engine is played against itself on the
  same openings. A change has to beat that self-play swing.
- **Held-out data.** Tuning uses one set of openings and bots; the decision uses another set that was
  never looked at during tuning.
- **Unknown is not safe.** Any search that runs out of time answers "unknown", and that is never
  treated as "no threat".

## V1: greedy window scoring

Precompute every five-cell window, score each empty cell by the windows through it, take a win,
otherwise block, otherwise play the best score.

- 300/300 win and block positions, 120/120 legality checks.
- Weakness: no look-ahead, so it cannot see a fork (two threats at once) one move ahead.

## V2: search arrives

Convolution-based window evaluation, a forced-four (VCF) search and alpha-beta.

- 200 games against the baseline bots: 199 won, 1 lost. Beat V1 20/20.
- A later review found a hidden flaw: the search used the whole time budget, so the final safety pass
  never ran, and a timed-out threat check was read as "safe".

## V3: honest forced-win search

- The forced-win search now answers *proven*, *refuted* or *unknown*.
- The opponent's forced wins are checked, and only moves that break them are kept.
- A separate time slice guarantees that the safety pass runs.
- Any internal error falls back to a simple loop-based player that always returns a legal move.

## V4: cropped analysis (dropped)

Analysing only the occupied part of the board gave the same moves (120/120 at fixed node counts) but
no speed-up, so it was dropped.

## V5: incremental board model

Stone counts per window are updated by make/unmake instead of being recomputed.

- 45 µs per search node instead of 154 µs (V3): 3.4 times cheaper.
- Same moves as V3 at equal node counts, so the gain is pure speed. With a tight time limit
  (50 ms), V5 swept 10 opening pairs against V3 and lost none.
- Release runs: 200 games, 200 won, maximum move time 164 ms.

## V5b: forced-win node floor (current engine)

A cold first call in a fresh MATLAB session is slow, and the forced-win time slice could expire after
only a few nodes, missing a 66-node win. V5b always searches at least 150 nodes before the clock can
stop it. Deep tactics: 156 of 159.

## V5e: evaluation experiments (not shipped)

Extra shape terms, killer moves and history ordering, all switchable.

- With everything off, V5e plays move-for-move like V5 (37/37 positions, identical node counts).
- No option beat V5 beyond the self-play noise floor on the held-out openings. Shape terms were also
  slightly worse at equal nodes, not only slower.

## V6: threat-space search through threes (not shipped)

An AND/OR search over open threes as well as fours (VCT).

- Found winning first moves in 17 puzzle positions that V5 misses even with much more time.
- In real games on held-out openings it showed no measurable edge over V5, so V5 stayed.

## V7: faster bookkeeping (not shipped)

Window values read from lookup tables, running counts of four-stone windows, and a stored state per
window for move ranking.

- Same move as V5b in 100 of 100 positions at a fixed node budget, so it is a pure speed change.
- About 1.4 times more nodes per move at the same time limit; average depth 4.35 to 4.69.
- Tuning against the training bots: no parameter change beat the noise floor (identical engines differed
  by 16 points over 224 games), so V7 keeps V5b's parameters.
- Held-out bots: 222-18 against V5b's 216-24, inside the noise.
- Against the baseline bots, V7 lost 2 games of 200 where V5b lost none, so by the rule fixed before
  the run, V5b stays the engine.

## V8: transposition table (not shipped)

The search remembers positions it has already scored, keyed by a hash of the stones (deterministic keys from a fixed
Park-Miller sequence, so no random numbers are used). Cached bounds cut off repeated subtrees, and the cached best move is
searched first.

- All edge cases and tactical positions pass; the incremental bookkeeping never drifts.
- About 0.3 to 0.4 moves deeper at the same effort; same move as V5b in 50 of 54 positions.
- A first benchmark that replays lost games from a few moves before the loss turned out too noisy to judge this: even three
  times more search changed only 2 of 107 results net, with 16 games flipping.
- A lower-noise benchmark compares moves with a long 8-10 s search on 311 positions from lost games. It does respond to search
  (three times more nodes: 239 to 258 matches), and V8 matches at least as often as V5b at every budget (265 vs 258 at the
  largest).
- In games against the held-out bots (480 games, same openings, both colours) V8 scored 225-15 and V5b 224-16. The rule set
  before the run required a lead of more than 16, so V5b stays.

## V9: opening book from long searches (not shipped)

A 15-second search picks a different move from the normal 0.2-second one in about a third of early positions, so a book of 125
early positions was computed with long searches. Positions are stored once for all 8 rotations and mirrors and for any
translation, and used only away from the board edges.

- Against the tuning bots, from an empty board: 55-5 instead of 51-9.
- Against the held-out bots: **52-8 instead of 59-1.** As second player, the long search answers a centre stone from two cells
  away instead of diagonally adjacent, and an opening-book sparring bot punishes it every time.
- Lesson: the evaluation is not reliable on a nearly empty board, so a longer search there does not produce better opening moves.
  This is the kind of result the held-out bots exist to catch.

## V10: evaluation fitted to game outcomes (not shipped)

About 30,000 quiet positions from 2,500 finished games between the sparring bots (held-out bots excluded) were fitted with
logistic regression: which window counts predict that the side to move goes on to win? The clearest signal was that an
opponent's three-in-a-window is almost as important as our own (0.88 of it, where V5b used 0.4). With those weights the engine
scored exactly the same as V5b against the tuning bots (188-12 each), so it was not taken further.

## Deep tactics benchmark

159 positions with proven answers: own forced wins, opponent forced wins, defending against threes,
forks, counter-attacks and edge decoys. Labels come from a separate prover and were replayed against
the engine and a near-random defender before use.

| Engine | Solved |
|---|---|
| V1 | 123 / 159 |
| V3 | 154 / 159 |
| V5 | 156 / 159 |

## Sparring arena

Thirteen sparring bots in different styles live in `bots/`: pattern scorers, a blocking-first bot, a
corner starter, a mirror bot, a noisy bot, a one-ply threat minimiser, minimax and alpha-beta
searchers, a threat-search bot, an opening-book bot, a randomised searcher and a slow deep searcher.

- The bots were split into a tuning group and a held-out group before any game was played.
- Head-to-head, 20 openings × both colours each: 466 won, 54 lost, no illegal moves or crashes.
- All 87 losses from the arena (round robin and head-to-head) were replayed to find the first provably
  lost move. None was a blunder with a known safe alternative: at the point where the prover can see
  the loss, the 40 nearest alternatives also lose. The real mistake happens earlier, in quiet moves.
- Most losses come against the searching bots, and when the engine moves second (54 losses moving
  second against 33 moving first).

## What matters most

The same engine with three times the thinking time beats the 0.2-second version clearly. Against the held-out bots, on the
same 240 games each, it lost 6 games instead of 20, a 70% cut, with its slowest move at 0.49 s. Search time,
not evaluation tweaks, is the biggest remaining lever, followed by seeing slow attacks through threes
earlier when moving second.
