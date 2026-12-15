type Pos = (Int, Int)
data Side = North | East | South | West deriving (Show, Eq, Ord)
type EdgePos = (Side, Int)
type Atoms = [Pos]
type Interactions = [(EdgePos, Marking)]
data Marking = Absorb | Reflect | Path EdgePos deriving (Show, Eq)


-- 1
-- fire a ray from each edge port of the n x n grid
calcBBInteractions :: Int -> Atoms -> Interactions
calcBBInteractions n atoms
  | n <= 0 = []
  | otherwise =
      [ buildInteraction (side, idx)
      | side <- [North, East, South, West],
        idx <- [1 .. n]
      ]
  where
    buildInteraction entry = (entry, traceRay n atoms entry)

-- start one step outside the grid and point inward
entryRay :: Int -> EdgePos -> (Pos, Pos)
entryRay _ (North, idx) = ((idx, 0), (0, 1))
entryRay n (South, idx) = ((idx, n + 1), (0, -1))
entryRay _ (West, idx) = ((0, idx), (1, 0))
entryRay n (East, idx) = ((n + 1, idx), (-1, 0))

-- absorption takes priority over deflection and reflection
-- (-dy, dx) and (dy, -dx) give the two forward diagonal offsets
traceRay :: Int -> Atoms -> EdgePos -> Marking
traceRay n atoms entry = stepRay startPos startDir True
  where
    (startPos, startDir) = entryRay n entry

    stepRay (cx, cy) (dx, dy) atEdge
      | (nx, ny) `elem` atoms = Absorb
      | diagOne && diagTwo =
          if atEdge then Reflect 
          else stepRay (cx, cy) (-dx, -dy) False
      | diagOne =
          if atEdge then Reflect 
          else stepRay (cx, cy) (dy, -dx) False
      | diagTwo = 
          if atEdge then Reflect 
          else stepRay (cx, cy) (-dy, dx) False
      | nx < 1 = finishRay (West, ny)
      | nx > n = finishRay (East, ny)
      | ny < 1 = finishRay (North, nx)
      | ny > n = finishRay (South, nx)
      | otherwise = stepRay (nx, ny) (dx, dy) False
      where
        nx = cx + dx
        ny = cy + dy
        diagOne = (nx - dy, ny + dx) `elem` atoms
        diagTwo = (nx + dy, ny - dx) `elem` atoms

    finishRay exitEdge
      | exitEdge == entry = Reflect
      | otherwise = Path exitEdge


-- 2
-- deduce all atom positions across valid placements of numAtoms atoms
solveBB :: Int -> Interactions -> Atoms
solveBB numAtoms interactions
  | numAtoms <= 0 || interactions == [] || maxEdgeCoord interactions <= 0 = []
  | otherwise = collectPositions [] (chooseAtoms numAtoms candidates)
  where
    gridSize = inferGridSize interactions
    candidates = candidatePositions gridSize interactions

    -- skip simulation if every position in combo was already confirmed
    collectPositions confirmed [] = reverse confirmed
    collectPositions confirmed (combo : rest)
      | allConfirmed combo confirmed = collectPositions confirmed rest
      | matchesInteractions gridSize interactions combo =
          collectPositions (addUnique confirmed combo) rest
      | otherwise = collectPositions confirmed rest

    allConfirmed [] _ = True
    allConfirmed (p : ps) confirmed
      | p `elem` confirmed = allConfirmed ps confirmed
      | otherwise = False

    addUnique acc [] = acc
    addUnique acc (p : ps)
      | p `elem` acc = addUnique acc ps
      | otherwise = addUnique (p : acc) ps

-- 4 * maxCoord ports means full input; otherwise use at least 8x8
inferGridSize :: Interactions -> Int
inferGridSize interactions
  | uniqueEntryCount == 4 * maxCoord = maxCoord
  | otherwise = max 8 maxCoord
  where
    maxCoord = maxEdgeCoord interactions
    uniqueEntryCount = countUniqueEntries [] interactions

    countUniqueEntries seen [] = length seen
    countUniqueEntries seen ((entry, _) : rest)
      | entry `elem` seen = countUniqueEntries seen rest
      | otherwise = countUniqueEntries (entry : seen) rest

maxEdgeCoord :: Interactions -> Int
maxEdgeCoord [] = 0
maxEdgeCoord (((_, entryIdx), Path (_, exitIdx)) : rest) =
  max (max entryIdx exitIdx) (maxEdgeCoord rest)
maxEdgeCoord (((_, entryIdx), _) : rest) =max entryIdx (maxEdgeCoord rest)

-- drop border cells that would force Absorb or Edge Reflection
candidatePositions :: Int -> Interactions -> [Pos]
candidatePositions gridSize interactions =
  [ (col, row)
  | col <- [1 .. gridSize],
    row <- [1 .. gridSize],
    not ((col, row) `elem` forbidden)
  ]
  where
    forbidden = forbiddenBorderCells gridSize interactions

forbiddenBorderCells :: Int -> Interactions -> [Pos]
forbiddenBorderCells _ [] = []
forbiddenBorderCells n ((entry, Path exitEdge) : rest) =
  borderTriple n entry ++ borderTriple n exitEdge ++ forbiddenBorderCells n rest
forbiddenBorderCells n ((entry, Reflect) : rest) =
  borderCell n entry : forbiddenBorderCells n rest
forbiddenBorderCells n (_ : rest) =forbiddenBorderCells n rest

borderCell :: Int -> EdgePos -> Pos
borderCell _ (North, idx) = (idx, 1)
borderCell n (South, idx) = (idx, n)
borderCell _ (West, idx) = (1, idx)
borderCell n (East, idx) = (n, idx)

borderTriple :: Int -> EdgePos -> [Pos]
borderTriple _ (North, idx) = [(idx - 1, 1), (idx, 1), (idx + 1, 1)]
borderTriple n (South, idx) = [(idx - 1, n), (idx, n), (idx + 1, n)]
borderTriple _ (West, idx) = [(1, idx - 1), (1, idx), (1, idx + 1)]
borderTriple n (East, idx) = [(n, idx - 1), (n, idx), (n, idx + 1)]

chooseAtoms :: Int -> [Pos] -> [Atoms]
chooseAtoms 0 _ = [[]]
chooseAtoms _ [] = []
chooseAtoms k (p : rest) = [ p : sub | sub <- chooseAtoms (k - 1) rest ] ++ chooseAtoms k rest

matchesInteractions :: Int -> Interactions -> Atoms -> Bool
matchesInteractions _ [] _ = True
matchesInteractions gridSize ((entry, mark) : rest) atoms
  | traceRay gridSize atoms entry == mark = matchesInteractions gridSize rest atoms
  | otherwise = False