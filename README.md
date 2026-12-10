# MATLAB Gomoku Engine

A five-in-a-row (Gomoku) AI written in plain MATLAB, built and tested on a Mac.

It plays on a 25×25 board, finds forced wins through chains of threats, sees the opponent's
forced wins coming, and searches several moves ahead with alpha-beta pruning. Each move takes
about 0.2 seconds. The engine is a single `.m` file and needs no toolboxes, no MEX and no
external libraries.

<p align="center">
  <img src="docs/images/sample-game.png" width="520" alt="A full game on the board: black (GomokuAI) completes a diagonal five on move 29">
</p>

## Contents

- [Quick start](#quick-start)
- [How it thinks](#how-it-thinks)
- [Results](#results)
- [How it was tested](#how-it-was-tested)
- [Project layout](#project-layout)
- [Development history](#development-history)
- [Known limits](#known-limits)

## Quick start

You need MATLAB R2016b or newer. It was developed on R2026b on Apple silicon.

```matlab
addpath(pwd, 'engine', 'harness', 'bots', 'tests')

A = zeros(25);                          % empty board, A(y, x): 0 empty, 1 and 2 are the players
[x, y] = GomokuAI(A, 1, 5)              % player 1 to move, five in a row wins

runMatch(@GomokuAI, @zooDeep, 'seed', 1)                    % one game against a sparring bot
runTournament({@GomokuAI, @zooThreat, @zooMirror}, {zeros(0,3)}, 1:3)   % round robin, swapped colours
testEngine(@GomokuAI)                   % 350 edge-case checks
run_tactical_suite(@GomokuAI)           % 420 tactical positions
```

From a terminal:

```bash
matlab -batch "addpath(pwd,'engine','harness','bots','tests'); testEngine(@GomokuAI)"
```

### The interface

```matlab
function [x, y] = GomokuAI(A, pl, lineLength)
```

| Argument | Meaning |
|---|---|
| `A` | board matrix, read as `A(y, x)`; `0` is empty, `1` and `2` are the two players |
| `pl` | the player to move (`1` or `2`) |
| `lineLength` | stones in a row needed to win (`5`; five or more counts) |
| `x, y` | the chosen column and row; it is always an empty cell |

The engine keeps no state between calls, uses no global or persistent variables, and never
calls the random number generator. The same position always gets the same answer, apart from
small timing differences.

## How it thinks

Every move goes through the same steps, cheapest and most certain first:

```mermaid
flowchart TD
    A[Board position] --> B{Can I win<br/>this move?}
    B -- yes --> W[Play the winning cell]
    B -- no --> C{Does the opponent<br/>win next move?}
    C -- yes --> K[Block it]
    C -- no --> D{Forced win for me<br/>with continuous fours?}
    D -- proven --> V[Play the first move<br/>of the forced win]
    D -- no --> E{Forced win<br/>for the opponent?}
    E -- yes --> F[Keep only moves<br/>that break it]
    E -- no --> G[Alpha-beta search<br/>over the best candidates]
    F --> G
    G --> S{Safety check:<br/>does my move allow<br/>a forced loss?}
    S -- no --> M[Play the move]
    S -- yes --> G2[Try the next best move] --> S
```

**Board model.** A 25×25 board holds 1,932 possible five-cell lines ("windows") across the
four directions. All of them are computed once. For each window the engine keeps how many stones
each player has in it. Placing or removing a stone updates only the windows through that cell,
so the evaluation stays incremental and cheap: about 45 µs per search node.

**Evaluation.** A window that holds only one player's stones is worth more the fuller it is. A
window that holds both colours is dead and worth nothing. A cell's attack and defence value is
the sum over the windows through it, which is also how moves are sorted for the search.

**Forced wins (VCF).** A "four" leaves exactly one cell to block. A chain of fours where every
reply is forced, ending in a double threat, is a proven win. The engine searches these chains on
its own side and on the opponent's. Each answer is one of three states: *proven*, *refuted* or
*unknown (ran out of time)*. An unknown result is never treated as safe.

**Search.** Negamax with alpha-beta pruning and iterative deepening runs over the most promising
cells near existing stones. A forced single reply does not use up search depth, and mate scores
count plies so the engine prefers the fastest win and the slowest loss.

**Safety net.** The chosen move is checked once more for a forced loss right after it. If
anything inside the engine throws an error, a small fallback player still returns a legal move
(win, block, or the best line score). The engine never plays an occupied cell.

## Results

Every number below comes from real runs logged during development.

### Against the sparring bots

Thirteen sparring bots, from simple heuristics to multi-move searchers, are in [`bots/`](bots).
Each game starts from one of 20 random openings and is played twice, once with each colour.

<p align="center">
  <img src="docs/images/win-rates.png" width="720" alt="Win rate against each sparring bot, split by moving first and moving second">
</p>

| | Games | Won | Lost |
|---|---|---|---|
| Against 13 sparring bots | 520 | 466 | 54 |
| Illegal moves or crashes | — | — | 0 |

The hardest opponents are the searching bots (`zooDeep`, `zooShape`, `zooRand`, `zooBook`),
especially when the engine moves second. Free-style Gomoku is a theoretical win for the first
player, so no engine wins every game. Each loss was replayed and checked; see
[How it was tested](#how-it-was-tested).

### Getting stronger over time

<p align="center">
  <img src="docs/images/progress.png" width="760" alt="Deep tactics benchmark: V1 123, V3 154, V5 156 of 159. Time per node: V3 154 µs, V5 45 µs">
</p>

The deep tactics benchmark has 159 positions with a proven correct answer: forced wins to find,
forced losses to avoid, and fake threats near the edge. The incremental board model (V5) made
each search node about 3.4 times cheaper than V3, so the same time budget searches deeper.

## How it was tested

- **Edge cases (350 checks).** Full board, one empty cell, stones on every edge and corner,
  small and non-square boards, shorter lines, and tactical positions under all eight board
  rotations and reflections.
- **Tactical suite (420 positions).** Generated wins and blocks, checked by an independent
  brute-force oracle, plus positions where only legality is checked.
- **Deep tactics (159 positions).** Labels come from a separate threat-space prover and were
  replayed against the engine and a near-random defender before use.
- **Fair comparisons.** Strong bots that play the same way every time mostly win or lose on who
  moves first. Versions are therefore compared on *opening pairs*: the same opening played with
  both colours, counting pairs where one side wins both games.
- **Held-out bots.** Before any tuning game, the sparring bots were split into a tuning group
  and a held-out group. A new version replaces the old one only if it also does better against
  bots it was never tuned on.
- **Loss forensics.** Every lost game is replayed backwards to find the first move after which
  the position was provably lost. It is then labelled a *blunder* (a safe alternative existed)
  or *already lost*. Blunders become permanent regression tests.
- **Robustness.** Hundreds of adversarial boards, plus an engine with a deliberately injected
  error: no illegal moves, no crashes, every answer on time.

## Project layout

| Path | What it holds |
|---|---|
| [`GomokuAI.m`](GomokuAI.m) | the engine: one self-contained file |
| [`engine/`](engine) | every development version, `gomokuV1` to `gomokuV10` |
| [`bots/`](bots) | sparring opponents in many styles: pattern scorers, minimax, threat search, opening book, randomised |
| [`harness/`](harness) | referee, win checker, brute-force oracle, threat prover, statistics |
| [`tests/`](tests) | tactical fixtures, deep-tactics positions, regression positions |
| `runMatch.m`, `runTournament.m`, `testEngine.m` | entry points |
| [`DEVELOPMENT.md`](DEVELOPMENT.md) | what was tried, what was kept and why |

## Development history

| Version | Idea | Outcome |
|---|---|---|
| V1 | greedy window scoring: win, block, best line | solid baseline, but blind to forks one move ahead |
| V2 | convolution-based evaluation, forced-four search, alpha-beta | much stronger; review showed the safety pass never ran |
| V3 | three-state forced-win search, opponent-win defence, safety pass | fixed V2's hidden flaw |
| V4 | analyse a cropped board only | same moves, no speed gain, dropped |
| V5 | incremental windows with make/unmake | 3.4× faster per node, deeper search |
| V5b | minimum node floor for the forced-win search | fixes a missed forced win on a cold first call; **current engine** |
| V5e | extra evaluation terms, killer and history ordering | no gain beyond noise on held-out openings, not shipped |
| V6 | threat-space search through open threes (VCT) | finds more puzzle wins, but no measurable gain in games, not shipped |
| V7 | lookup tables and running threat counts | 1.4× more nodes, same moves; no measurable gain in games, not shipped |
| V8 | transposition table | about 0.4 moves deeper, slightly better move quality; same game results, not shipped |
| V9 | opening book from 15 s searches | better against tuning bots, worse against held-out bots, not shipped |
| V10 | evaluation weights fitted to game outcomes | same results as V5b, not shipped |

The full story, including the experiments that failed, is in [DEVELOPMENT.md](DEVELOPMENT.md).

## Known limits

- Forced wins through open threes are found only as deep as the main search reaches. Most
  remaining losses come from such slow attacks, seen too late.
- Thinking time is the main lever: with three times the time (0.6 s per move) the engine lost
  6 of 240 games against the held-out bots instead of 20. The budget is set by `P.searchTime` and `P.totalTime` in the engine's parameter block.
- The engine plays free-style rules (five or more wins) with no opening restrictions.

## License

[MIT](LICENSE)
