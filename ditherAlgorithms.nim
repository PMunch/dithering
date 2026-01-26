import std/[sequtils, math, strutils, os, random, algorithm, monotimes, stats]
import hilbert, app_pattern
import nimPNG

type
  Algorithm* = enum
    none,
    thr, # Thresholding
    od, # One-directional error propagation
    fs, # Floyd-Steinberg
    ffs, # False Floyd-Steinberg
    fsps, # Floyd-Steinberg with error seeded by blue-noise
    jjn, # Jarvice, Judice, and Ninke
    st, # Stucki
    bu, # Burkes
    si, # Sierra
    si2, # Two-row Sierra
    sil, # Sierra Lite
    atk, # Atkinson
    ods, fss, ffss, jjns, sts, bus, sis, si2s, sils, atks, # Same as above, but in a serpentine pattern
    ri, # Riersma
    app, # Dizzy dither (by Liam Appelbe)
    appg, # Dizzy dither, but spreads error differently based on how much error there is
    oapp, # Dizzy dither, but instead of using random order uses bayer matrix order
    oappg, # Combination of the above
    appi, appip, # Uses a random pattern but which is parallelizeable, last one tries to minimize number of pixels processed without error
    bn, # Blue noise
    bn_edge, # Blue noise dithering with manually applied edge detection filter
    bns, # Blue noise, small pattern
    bnp, # Blue noise, modified to create perfect half-gray pattern
    bnp2, # Same, different approach,
    wn, # White noise
    by1, by2, by3, by4, # Bayer Matrix, 2/4/8/16 pixels big
    ad1, ad2, ad3, ad4, # A dither, four different modes
    dg, # Attempt at graphics card error diffusion algorithm
    bne, bnse, bnpe, bnp2e, wse, by1e, by2e, by3e, by4e, ad1e, ad2e, ad3e, ad4e # Same as above, but with simple edge-detection added

proc dither(png: PngResult[seq[uint8]], algorithm: Algorithm, colours = 2) =
  if colours < 2: return
  let step = 255.0 / colours.float
  var steps: seq[float]
  for i in 1..<colours:
    steps.add (if steps.len == 0: 0.0 else: steps[^1]) + step
  template quantize(x: float): float =
    block:
      var s = 0
      for i, step in steps:
        if x > step: s = i + 1
        else: s = i; break
      if s == 0: 0.0
      elif s == steps.len: 255.0
      else: step * (s.float + 0.5)
  case algorithm:
  of none: return
  of od..atks:
    var errors = newSeqWith(png.height, newSeq[float](png.width))
    if algorithm == fsps:
      var patres = loadPng(seq[uint8], "pattern_bn.png", LCT_GREY, 8)
      if not patres.isOk:
        stderr.writeLine "Unable to load pattern_bn.png"
        quit 1
      let pattern = patres.value
      for x in 0..<png.width:
        var mask = pattern.data[x mod pattern.width]
        let
          colour = png.data[x].float
          newColour = quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 255.0) - 0.5))
        errors[0][x] = newColour - colour

    for y in 0..<png.height:
      for x in 0..<png.width:
        let (x, colour, newColour, error, edge1, edge2, dir) =
          if algorithm in od..atk:
            let
              colour = png.data[y*png.width + x].float + errors[y][x]
              newColour = quantize(colour)
              error = colour - newColour
            (x, colour, newColour, error, 1, png.width, 1)
          else:
            let
              x = if y mod 2 == 0: x else: png.width - 1 - x
              colour = png.data[y*png.width + x].float + errors[y][x]
              newColour = quantize(colour)
              error = colour - newColour
            if y mod 2 == 0:
              (x, colour, newColour, error, 1, png.width, 1)
            else:
              (x, colour, newColour, error, png.width, 1, -1)
          #error = png.data[y*png.width + x].float
          #newColour =
          #  if colour > 127:
          #    255.0
          #  else:
          #    0.0
          #error = colour - newColour
        case algorithm:
        of od, ods:
          # Simple 1D error dissipation
          if x != edge2 - 1:
            errors[y][x + 1*dir] = error
        of fs, fsps, fss:
          # Floyd-Steinberg, serpentine pattern
          let errorStep = error / 16
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 7 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += errorStep
          if y != png.height - 1:
            errors[y+1][x] += 5 * errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += 3 * errorStep
        of ffs, ffss:
          let errorStep = error / 8
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 3 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += 2 * errorStep
          if y != png.height - 1:
            errors[y+1][x] += 3 * errorStep
        of jjn, jjns:
          # Jarvis, Judice, and Ninke
          let errorStep = error / 48
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 7 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += 5 * errorStep
            if y < png.height - 2:
              errors[y+2][x + 1*dir] += 3 * errorStep
          if x < edge2 - 2:
            errors[y][x + 2*dir] += 5 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 2*dir] += 3 * errorStep
            if y < png.height - 2:
              errors[y+2][x + 2*dir] += errorStep
          if y != png.height - 1:
            errors[y+1][x] += 7 * errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += 5 * errorStep
            if x > edge1:
              errors[y+1][x - 2*dir] += 3 * errorStep
          if y < png.height - 2:
            errors[y+2][x] += 5 * errorStep
            if x != edge1 - 1:
              errors[y+2][x - 1*dir] += 3 * errorStep
            if x > edge1:
              errors[y+2][x - 2*dir] += 1 * errorStep
        of st, sts:
          # Stucki
          let errorStep = error / 42
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 8 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += 4 * errorStep
            if y < png.height - 2:
              errors[y+2][x + 1*dir] += 2 * errorStep
          if x < edge2 - 2:
            errors[y][x + 2*dir] += 4 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 2*dir] += 2 * errorStep
            if y < png.height - 2:
              errors[y+2][x + 2*dir] += errorStep
          if y != png.height - 1:
            errors[y+1][x] += 8 * errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += 4 * errorStep
            if x > edge1:
              errors[y+1][x - 2*dir] += 2 * errorStep
          if y < png.height - 2:
            errors[y+2][x] += 4 * errorStep
            if x != edge1 - 1:
              errors[y+2][x - 1*dir] += 2 * errorStep
            if x > edge1:
              errors[y+2][x - 2*dir] += 1 * errorStep
        of bu, bus:
          # Burkes
          let errorStep = error / 32
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 8 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += 4 * errorStep
          if x < edge2 - 2:
            errors[y][x + 2*dir] += 4 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 2*dir] += 2 * errorStep
          if y != png.height - 1:
            errors[y+1][x] += 8 * errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += 4 * errorStep
            if x > edge1:
              errors[y+1][x - 2*dir] += 2 * errorStep
        of si, sis:
          # Sierra
          let errorStep = error / 32
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 5 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += 4 * errorStep
            if y < png.height - 2:
              errors[y+2][x + 1*dir] += 2 * errorStep
          if x < edge2 - 2:
            errors[y][x + 2*dir] += 3 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 2*dir] += 2 * errorStep
          if y != png.height - 1:
            errors[y+1][x] += 5 * errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += 4 * errorStep
            if x > edge1:
              errors[y+1][x - 2*dir] += 2 * errorStep
          if y < png.height - 2:
            errors[y+2][x] += 3 * errorStep
            if x != edge1 - 1:
              errors[y+2][x - 1*dir] += 2 * errorStep
        of si2, si2s:
          # Two-row Sierra
          let errorStep = error / 16
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 4 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += 2 * errorStep
          if x < edge2 - 2:
            errors[y][x + 2*dir] += 3 * errorStep
            if y != png.height - 1:
              errors[y+1][x + 2*dir] += errorStep
          if y != png.height - 1:
            errors[y+1][x] += 3 * errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += 2 * errorStep
            if x > edge1:
              errors[y+1][x - 2*dir] += errorStep
        of sil, sils:
          # Sierra Lite
          let errorStep = error / 4
          if x != edge2 - 1:
            errors[y][x + 1*dir] += 2 * errorStep
          if y != png.height - 1:
            errors[y+1][x] += errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += errorStep
        of atk, atks:
          # Atkinson
          let errorStep = error / 8
          if x != edge2 - 1:
            errors[y][x + 1*dir] += errorStep
            if y != png.height - 1:
              errors[y+1][x + 1*dir] += errorStep
          if x < edge2 - 2:
            errors[y][x + 2*dir] += errorStep
          if y != png.height - 1:
            errors[y+1][x] += errorStep
            if x != edge1 - 1:
              errors[y+1][x - 1*dir] += errorStep
          if y < png.height - 2:
            errors[y+2][x] += errorStep
        else: discard
        png.data[y*png.width + x] = newColour.uint8
  of ri:
    var
      errorList = newSeq[float](4)
      weights = newSeq[float](4)
    let b = E.pow(ln(1/weights.len) / (weights.high.float))
    for i, w in weights.mpairs:
      w = b.pow(i.float)
    #echo weights
    traverseHilbert(png.width, png.height, proc (x, y, dist: int) =
      #echo x, ", ", y
      if x < png.width and y < png.height:
        let pixel = y * png.width + x
        var colour = png.data[pixel].float
        echo colour
        for i in 0..weights.high:
          colour += errorList[(dist - i).euclMod(weights.len)] * weights[i]
        echo colour
        var newColour = quantize(colour)
        echo newColour
        let error = png.data[pixel].float - newColour
        errorList[(dist + 1).euclMod(weights.len)] = error #max(-127, min(error, 127))
        png.data[pixel] = newColour.uint8
        echo errorList
      else:
        errorList = newSeq[float](errorList.len)
    )
  of app:
    # Algorithm proposed by Liam Appelbe: https://liamappelbe.medium.com/dizzy-dithering-2ae76dbceba1
    var
      errors = newSeq[float](png.width * png.height)
      mask = newSeq[uint8](png.data.len)
      maskCount = 0

    let
      m = nextPowerOfTwo(png.data.len)
      rand_odds = [rand(m) or 1, rand(m) or 1, rand(m) or 1, rand(m) or 1, rand(m) or 1]
      rand_anys = [rand(m), rand(m), rand(m), rand(m), rand(m)]
    for p in 0..<m:
      var pixel = p
      for i in 0..4:
        pixel = ((pixel * rand_odds[i]) mod m) xor rand_anys[i]
      if pixel > png.data.high: continue
      if errors[pixel] == 0:
        mask[pixel] = 255
        inc maskCount
      let colour = png.data[pixel].float + errors[pixel]
      var newColour = quantize(colour)
      png.data[pixel] = newColour.uint8
      let error = colour - newColour
      template loop(body: untyped) =
        for y in -1..1:
          for x in -1..1:
            if x == 0 and y == 0: continue
            let idx {.inject.} = pixel + png.width * y + x
            if idx notin png.data.low..png.data.high: continue
            if png.data[idx] notin {0'u8, 255'u8}:
              let weight {.inject.} =
                if y == 0 or x == 0: 1.0 # Orthogonal
                else: 0.1 # Diagonal
              body

      var denom = 0.0
      loop:
        denom += weight
      if denom > 0:
        loop:
          errors[idx] += error * weight / denom
    echo maskCount, " pixels placed without an error"
    discard savePng("app_mask.png", mask, LCT_GREY, 8, png.width, png.height)
  of appg:
    # Algorithm proposed by Liam Appelbe: https://liamappelbe.medium.com/dizzy-dithering-2ae76dbceba1
    # The error diffusion patterns are created so that high errors propagate over a larger area than small errors
    var
      errors = newSeq[int](png.width * png.height)
      mask = newSeq[uint8](png.data.len)
      errorPatterns: seq[seq[uint8]]
    for i in 1..128:
      var patres = loadPng(seq[uint8], "distances/" & $i & ".png", LCT_GREY, 8)
      if not patres.isOk:
        echo "Couldn't load ", i
        quit 1
      errorPatterns.add patres.value.data
    let
      m = nextPowerOfTwo(png.data.len)
      rand_odds = [rand(m) or 1, rand(m) or 1, rand(m) or 1, rand(m) or 1, rand(m) or 1]
      rand_anys = [rand(m), rand(m), rand(m), rand(m), rand(m)]
    for p in 0..<m:
      var pixel = p
      for i in 0..4:
        pixel = ((pixel * rand_odds[i]) mod m) xor rand_anys[i]
      if pixel > png.data.high: continue
      if errors[pixel] == 0:
        mask[pixel] = 255
      let colour = png.data[pixel].float + errors[pixel].float
      var newColour = quantize(colour)
      png.data[pixel] = newColour.uint8
      var error = colour - newColour
      template loop(body: untyped) =
        for y in -3..3:
          for x in -3..3:
            if x == 0 and y == 0: continue
            let idx {.inject.} = pixel + png.width * y + x
            if idx notin png.data.low..png.data.high: continue
            if png.data[idx] notin {0'u8, 255'u8}:
              let weight {.inject.} = errorPatterns[min(error.int.abs - 1, errorPatterns.high)][7 * (3 + y) + (3 + x)].int * error.sgn
              body

      if error.int == 0: continue
      var denom = 0.0
      while error.abs > 0:
        echo error
        loop:
          denom += weight.float
          errors[idx] += weight
        if denom == 0: break
        error -= denom
        denom = 0
      echo "-----"

    discard savePng("app_mask.png", mask, LCT_GREY, 8, png.width, png.height)
  of oapp:
    # Algorithm proposed by Liam Appelbe: https://liamappelbe.medium.com/dizzy-dithering-2ae76dbceba1
    # Instead of using random pattern, use bayer pattern (can be parallelized)
    # If using a larger area to spread the error and use 1/distance to pixel for the weight it takes on a halftone appearance
    var
      errors = newSeq[float](png.width * png.height)
      mask = newSeq[uint8](png.data.len)

    let patres = loadPng(seq[uint8], "pattern_bym.png", LCT_GREY, 8)
    if not patres.isOk:
      stderr.writeLine "Unable to load pattern_bym.png"
      quit 1
    let
      pattern = patres.value
      order = pattern.data.sorted.deduplicate(true)

    echo pattern.width, "x", pattern.height
    echo order

    for i in 0..order.high:
      for ii in 0..pattern.data.high:
        if order[i] == pattern.data[ii]:
          for y in countup(0, png.height - 1, pattern.height):
            for x in countup(0, png.width - 1, pattern.width):
              var pixel = y * png.width + x + (ii div pattern.width) * png.width + (ii mod pattern.width)
              if pixel > errors.high: continue
              if errors[pixel] == 0:
                mask[pixel] = 255
              let colour = png.data[pixel].float + errors[pixel]
              var newColour = quantize(colour)
              png.data[pixel] = newColour.uint8
              let error = colour - newColour
              template loop(body: untyped) =
                for y in -1..1:
                  for x in -1..1:
                    if x == 0 and y == 0: continue
                    let idx {.inject.} = pixel + png.width * y + x
                    if idx notin png.data.low..png.data.high: continue
                    if png.data[idx] notin {0'u8, 255'u8}:
                      let weight {.inject.} =
                        if y == 0 or x == 0: 1.0 # Orthogonal
                        else: 0.1 # Diagonal
                      #let weight {.inject.} = 1 / (
                      #  sqrt(abs(y).float.pow(2) + abs(x).float.pow(2))
                      #)
                      body

              var denom = 0.0
              loop:
                denom += weight
              if denom > 0:
                loop:
                  errors[idx] += error * weight / denom
          #break
    discard savePng("app_mask.png", mask, LCT_GREY, 8, png.width, png.height)
  of oappg:
    # Algorithm proposed by Liam Appelbe: https://liamappelbe.medium.com/dizzy-dithering-2ae76dbceba1
    # Instead of using random pattern, use bayer pattern (can be parallelized)
    # If using a larger area to spread the error and use 1/distance to pixel for the weight it takes on a halftone appearance
    var
      errors = newSeq[int](png.width * png.height)
      mask = newSeq[uint8](png.data.len)
      errorPatterns: seq[seq[uint8]]

    let patres = loadPng(seq[uint8], "pattern_bym.png", LCT_GREY, 8)
    if not patres.isOk:
      stderr.writeLine "Unable to load pattern_bym.png"
      quit 1

    for i in 1..128:
      var patres = loadPng(seq[uint8], "distances/" & $i & ".png", LCT_GREY, 8)
      if not patres.isOk:
        echo "Couldn't load ", i
        quit 1
      errorPatterns.add patres.value.data
    let
      pattern = patres.value
      order = pattern.data.sorted.deduplicate(true)

    echo pattern.width, "x", pattern.height
    echo order

    for i in 0..order.high:
      for ii in 0..pattern.data.high:
        if order[i] == pattern.data[ii]:
          for y in countup(0, png.height - 1, pattern.height):
            for x in countup(0, png.width - 1, pattern.width):
              var pixel = y * png.width + x + (ii div pattern.width) * png.width + (ii mod pattern.width)
              if pixel > errors.high: continue
              if errors[pixel] == 0:
                mask[pixel] = 255
              let colour = png.data[pixel].float + errors[pixel].float
              var newColour = quantize(colour)
              png.data[pixel] = newColour.uint8
              var error = colour - newColour
              template loop(body: untyped) =
                for y in -3..3:
                  for x in -3..3:
                    if x == 0 and y == 0: continue
                    let idx {.inject.} = pixel + png.width * y + x
                    if idx notin png.data.low..png.data.high: continue
                    if png.data[idx] notin {0'u8, 255'u8}:
                      let weight {.inject.} = errorPatterns[min(error.int.abs - 1, errorPatterns.high)][7 * (3 + y) + (3 + x)].int * error.sgn
                      body

              if error.int == 0: continue
              var denom = 0.0
              while error.abs > 0:
                echo error
                loop:
                  denom += weight.float
                  errors[idx] += weight
                if denom == 0: break
                error -= denom
                denom = 0
    discard savePng("app_mask.png", mask, LCT_GREY, 8, png.width, png.height)
  of appi, appip:
    # Algorithm proposed by Liam Appelbe: https://liamappelbe.medium.com/dizzy-dithering-2ae76dbceba1
    # This uses an order of pixels designed to be paralleliseable on GPUs
    var
      errors = newSeq[float](png.width * png.height)
      layers = if algorithm == appi: generatePatterns() else: generatePatternsPreference()
      mask = newSeq[uint8](png.data.len)
      maskCount = 0

    #for step in 0..1:
    #  if step == 1:
    #    for x in 53..67:
    #      for y in 288..304:
    #        png.data[x + y * png.width] = 42
    #        errors[x + y * png.width] = 0
    #    for x in 295..309:
    #      for y in 288..304:
    #        png.data[x + y * png.width] = 212
    #        errors[x + y * png.width] = 0
    when true:
      let start = getMonoTime()
      for layer in layers:
        for point in layer:
          for xx in countup(0, png.width, patternSize):
            for yy in countup(0, png.height, patternSize):
              #if step == 1 and ((xx + point.x notin 53..67 or yy + point.y notin 288..304) and (xx + point.x notin 295..309 or yy + point.y notin 288..304)): continue
              if xx + point.x notin 0..<png.width or yy + point.y notin 0..<png.height: continue
              let pixel = xx + point.x + (yy + point.y) * png.width
              #if errors[pixel] == 0:
              #  mask[pixel] = 255
              #  inc maskCount
              let
                colour = png.data[pixel].float + errors[pixel]
                newColour = quantize(colour)
                error = colour - newColour
              #if xx + point.x in 53..67 or yy + point.y in 288..304:
              #  echo step, ": ", colour
              png.data[pixel] = newColour.uint8
              template loop(body: untyped) =
                for y in -1..1:
                  for x in -1..1:
                    if x == 0 and y == 0: continue
                    let idx {.inject.} = pixel + png.width * y + x
                    if idx notin png.data.low..png.data.high: continue
                    if png.data[idx] notin {0'u8, 255'u8}:
                      #let weight {.inject.} = (sqrt(8.0) - sqrt((x*x + y*y).float))/2
                      let weight {.inject.} =
                        if y == 0 or x == 0: 1.0 # Orthogonal
                        else: 0.4 # Diagonal
                      body

              var denom = 0.0
              loop:
                denom += weight
              if denom > 0:
                loop:
                  errors[idx] += error * weight / denom
      echo getMonoTime() - start
    #echo maskCount, " pixels placed without an error"
    #discard savePng("app_mask.png", mask, LCT_GREY, 8, png.width, png.height)
    var errorImage: seq[uint8]
    for error in errors:
      errorImage.add error.clamp(0.0, 255.0).uint8
    discard savePng("errors.png", errorImage, LCT_GREY, 8, png.width, png.height)
  of bn..by4:
    var patres = loadPng(seq[uint8], "pattern_" & $algorithm & ".png", LCT_GREY, 8)
    if not patres.isOk:
      stderr.writeLine "Unable to load pattern_" & $algorithm & ".png"
      quit 1
    let pattern = patres.value

    let start = getMonoTime()
    for y in 0..<png.height:
      for x in 0..<png.width:
        var colour = png.data[y*png.width + x]
        var mask = pattern.data[(y mod pattern.height)*pattern.width + (x mod pattern.width)]
        let newColour = quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 254.9) - 0.5)).uint8
        #  if colour == 0 or colour < mask:
        #    0'u8
        #  else:
        #    255'u8
        png.data[y*png.width + x] = newColour
    echo getMonoTime() - start
  of bne..ad4e:
    var patres = loadPng(seq[uint8], "pattern_" & ($algorithm)[0..^2] & ".png", LCT_GREY, 8)
    #if not patres.isOk and algorithm notin ad1e..ad4e:
    #  stderr.writeLine "Unable to load pattern_" & ($algorithm)[0..^2] & ".png"
    #  quit 1
    let pattern =
      if patres.isOk:
        patres.value
      elif algorithm in ad1e..ad4e:
        default(PNGResult[seq[uint8]])
      else:
        stderr.writeLine "Unable to load pattern_" & ($algorithm)[0..^2] & ".png"
        quit 1

    var output = newSeq[uint8](png.data.len)

    for y in 0..<png.height:
      for x in 0..<png.width:
        var samples: seq[float]
        for xx in -1..1:
          for yy in -1..1:
            if x + xx >= 0 and x + xx < png.width and
               y + yy >= 0 and y + yy < png.height:
              samples.add png.data[(y + yy)*png.width + x + xx].float
        var stats: RunningStat
        stats.push samples
        let
          blend = min(samples.standardDeviation / 127, 1.0)
          colour = png.data[y*png.width + x]
          c = 0
          mask = case algorithm:
            of ad1e:
              (((x xor y * 149) * 1234) and 511).float / 511.0
            of ad2e:
              ((((x + c * 17) xor y * 149) * 1234) and 511).float / 511.0
            of ad3e:
              (((x + y * 237) * 119) and 255).float / 255.0
            of ad4e:
              ((((x + c * 67) + y * 236) * 119) and 255).float / 255.0
            else: pattern.data[(y mod pattern.height)*pattern.width + (x mod pattern.width)].float / 254.9
          newMask = (mask - 0.5) * (1.0 - blend)
          newColour = quantize(colour.float + (254.5 / (colours - 1).float) * newMask).uint8
          #newMask = (mask - 0.5)
          #newColour = quantize(clamp((colour.float - 128) * (1 + blend*4) + 128, 0, 255) + (254.5 / (colours - 1).float) * newMask).uint8
        output[y*png.width + x] = newColour
    png.data = output
  of dg:
    let
      blockSize = 7
      factor = 0.3
      prePopulateError = false
    var patres = loadPng(seq[uint8], "pattern_bn.png", LCT_GREY, 8)
    if not patres.isOk:
      stderr.writeLine "Unable to load pattern_bn.png"
      quit 1
    let pattern = patres.value
    template loopGrid(body: untyped): untyped =
      for yy {.inject.} in 0..<blockSize:
        for xx {.inject.} in 0..<blockSize:
          if y + yy < png.height and x + xx < png.width:
            let
              x {.inject.} = x + xx
              y {.inject.} = y + yy
            body
    template patternLookup(x, y): untyped =
      pattern.data[(y mod pattern.height)*pattern.width + (x mod pattern.width)]
    template loopError(body: untyped) =
      for yy in -1..1:
        for xx in -1..1:
          if yy == 0 and xx == 0: continue
          let
            eidx {.inject.} = (yy + brightestLoc[1] - y) * blockSize + xx + brightestLoc[0] - x
            x {.inject.} = xx + brightestLoc[0]
            y {.inject.} = yy + brightestLoc[1]
            pidx {.inject.} = y * png.width + x
          if pidx notin png.data.low..png.data.high or eidx notin errors.low..errors.high: continue
          if png.data[pidx] != 255'u8:
            let weight {.inject.} =
              if yy == 0 or xx == 0: 1.0 # Orthogonal
              else: 0.1 # Diagonal
            body

    for y in countup(0, png.height - 1, blockSize):
      for x in countup(0, png.width - 1, blockSize):
        var
          whites = 0
          errors = newSeq[float](blockSize * blockSize)
        loopGrid:
          let
            colour = png.data[y*png.width + x]
            mask = patternLookup(x, y)
          if colour == 255: # Fudge pure white pixels down one level before processing as pure white is used as a flag for set pixels
            png.data[y*png.width + x] = 254
          if 255'u8 == quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 255.0) - 0.5)).uint8:
            inc whites
          #if colour != 0 and colour >= mask:
          #  inc whites
          if prePopulateError:
            if xx == 0 and x - 1 > 0:
              let
                colour = png.data[y*png.width + x - 1]
                mask = patternLookup(x - 1, y)
              errors[yy*blockSize] = (colour.float - quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 255.0) - 0.5))) / 8
            if xx == blockSize - 1 and x + 1 < png.width:
              let
                colour = png.data[y*png.width + x + 1]
                mask = patternLookup(x + 1, y)
              errors[yy*blockSize + blockSize - 1] = (colour.float - quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 255.0) - 0.5))) / 8
            if yy == 0 and y - 1 > 0:
              let
                colour = png.data[(y - 1)*png.width + x]
                mask = patternLookup(x, y - 1)
              errors[xx] = (colour.float - quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 255.0) - 0.5))) / 8
            if yy == blockSize and y + 1 < png.height:
              let
                colour = png.data[(y + 1)*png.width + x]
                mask = patternLookup(x, y + 1)
              errors[(blockSize - 1)*blockSize + xx] = (colour.float - quantize(colour.float + (254.5 / (colours - 1).float) * ((mask.float / 255.0) - 0.5))) / 8
        for i in 0..<whites:
          var
            brightest = 0.0
            brightestLoc = (x, y)
          loopGrid:
            let pixel = png.data[y*png.width + x].float + errors[yy*blockSize + xx]
            #if png.data[y*png.width + x] != 255 and (pixel > brightest or (pixel == brightest and patternLookup(x, y) < patternLookup(brightestLoc[0], brightestLoc[1]))):
            if png.data[y*png.width + x] != 255 and pixel + patternLookup(x, y).float * factor > brightest + patternLookup(brightestLoc[0], brightestLoc[1]).float * factor:
              brightest = pixel
              brightestLoc = (x, y)
          let error = png.data[brightestLoc[1]*png.width + brightestLoc[0]].float - 255.0# + errors[(brightestLoc[1] mod 3)*3 + (brightestLoc[0] mod 3)].float
          png.data[brightestLoc[1]*png.width + brightestLoc[0]] = 255

          var denom = 0.0
          loopError:
            denom += weight
          if denom > 0:
            loopError:
              errors[eidx] += error * weight / denom

          brightest = 0
          brightestLoc = (x, y)
        loopGrid:
          if png.data[y*png.width + x] != 255:
            png.data[y*png.width + x] = 0

  of ad1..ad4, thr:
    for y in 0..<png.height:
      for x in 0..<png.width:
        var colour = png.data[y*png.width + x]
        let newColour =
          case algorithm:
          of thr:
            quantize(colour.float).uint8
            #if colour < 127: 0'u8
            #else: 255'u8
          of ad1..ad4:
            let
              c = 0
              mask =
                case algorithm:
                of ad1:
                  (((x xor y * 149) * 1234) and 511).float / 511.0
                of ad2:
                  ((((x + c * 17) xor y * 149) * 1234) and 511).float / 511.0
                of ad3:
                  (((x + y * 237) * 119) and 255).float / 255.0
                of ad4:
                  ((((x + c * 67) + y * 236) * 119) and 255).float / 255.0
                else: 0
            #(floor(colour.float / 255 + mask) * 255.0).uint8
            quantize(colour.float + (254.5 / (colours - 1).float) * (mask.float - 0.5)).uint8
          else: 0
        png.data[y*png.width + x] = newColour
# TODO:
# Riemersma
# GPU dither:
#   Loop at 3x3 area around pixel in blue noise pattern and in image
#   Tweak threshold to minimize error, apply to only this pixel

when isMainModule:
  let
    file = paramStr(1)
    dalgorithm = paramStr(2).parseEnum[:Algorithm]
  var res = loadPng(seq[uint8], file, LCT_GREY, 8)
  if not res.isOk:
    stderr.writeLine "Unable to load image"
    quit 1
  var png = res.value
  echo png.width
  echo png.height

  if paramCount() > 2:
    dither(png, dalgorithm, paramStr(3).parseInt)
  else:
    dither(png, dalgorithm)

  let split = splitFile(file)
  discard savePng(split.dir / "dithered" / split.name & "_" & $dalgorithm & split.ext, png.data, LCT_GREY, 8, png.width, png.height)
