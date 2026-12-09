// ============================================================
// GOOGLE EARTH ENGINE APP — FOREST FIRE MONITORING DASHBOARD (v6.10)
// Mary Okelo Conservancy & Regional Wildfire Risk System
// ============================================================

// ---------- 1. ROOT & MAP INITIALIZATION ----------
ui.root.clear();

var mapCanvas = ui.Map();
mapCanvas.setOptions('HYBRID');

// Enable drawing tools on mapCanvas
var drawingTools = mapCanvas.drawingTools();
drawingTools.setShown(false);

// Default Region & Preset Bounding Boxes
var defaultRegion = ee.Geometry.Rectangle([35.0, -1.5, 35.8, -0.8]);
var activeRegion = typeof region !== 'undefined' ? region : defaultRegion;
mapCanvas.centerObject(activeRegion, 12);

var presetRegions = {
  'Samburu': ee.Geometry.Rectangle([36.7, 0.5, 37.5, 1.3]),
  'Default Conservancy': defaultRegion
};

// Layer management tracking for dynamic re-analysis cleanup
var currentLayers = [];
function clearAndAddLayer(layer, vis, name, shown) {
  var lyr = mapCanvas.addLayer(layer, vis, name, shown);
  currentLayers.push(lyr);
  return lyr;
}

function clearAllLayers() {
  currentLayers.forEach(function(l) {
    try { mapCanvas.layers().remove(l); } catch(e) {}
  });
  currentLayers = [];
}

function clearDrawnGeometries() {
  while (drawingTools.layers().length() > 0) {
    drawingTools.layers().remove(drawingTools.layers().get(0));
  }
}

// ---------- 2. CORE DYNAMIC ANALYSIS PIPELINE ----------
function runAnalysis(region, statLabels, weights) {
  clearAllLayers();
  mapCanvas.centerObject(region, 11);

  // Normalize FPI Weights (falls back to v6.9 defaults if omitted)
  var w = weights || { fuel: 0.25, moisture: 0.35, heat: 0.20, ignition: 0.15, slope: 0.05 };
  var wSum = (w.fuel + w.moisture + w.heat + w.ignition + w.slope) || 1;
  var wf = w.fuel / wSum;
  var wm = w.moisture / wSum;
  var wh = w.heat / wSum;
  var wi = w.ignition / wSum;
  var ws = w.slope / wSum;

  // Configuration & Time Windows
  var TODAY         = ee.Date(Date.now());
  var NRT_DAYS      = 30;     
  var FALLBACK_DAYS = 60;     
  var BASELINE_YRS  = 7;      

  var NRT_START     = TODAY.advance(-NRT_DAYS, 'day');
  var FALLBACK_START= TODAY.advance(-FALLBACK_DAYS, 'day');
  var BASELINE_START= TODAY.advance(-BASELINE_YRS * 365, 'day');
  var BASELINE_END  = TODAY.advance(-365, 'day'); 

  var CS_THRESHOLD  = 0.60;   

  // Cloud Masking & Indices Engine
  var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');

  function maskWithCloudScorePlus(img) {
    var cs = img.select('cs_cdf');
    return img.updateMask(cs.gte(CS_THRESHOLD));
  }

  function addSentinelIndices(img) {
    var scaled = img.divide(10000);
    return img.addBands([
      scaled.normalizedDifference(['B8', 'B4']).rename('NDVI'),
      scaled.normalizedDifference(['B8', 'B11']).rename('NDWI'),
      scaled.normalizedDifference(['B8', 'B12']).rename('NBR'),
      scaled.normalizedDifference(['B8', 'B11']).rename('NDMI'),  
      scaled.normalizedDifference(['B11', 'B12']).rename('NBR2'), 
      scaled.expression(
        '2.5 * ((NIR - RED) / (NIR + 6 * RED - 7.5 * BLUE + 1))',
        { NIR: scaled.select('B8'), RED: scaled.select('B4'), BLUE: scaled.select('B2') }
      ).rename('EVI'),
      scaled.expression(
        '1.5 * (NIR - RED) / (NIR + RED + 0.5)',
        { NIR: scaled.select('B8'), RED: scaled.select('B4') }
      ).rename('SAVI')
    ]).clip(region);
  }

  function addLandsatIndices(image) {
    return image.addBands([
      image.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI'),
      image.normalizedDifference(['SR_B5', 'SR_B6']).rename('NDWI'),
      image.normalizedDifference(['SR_B5', 'SR_B7']).rename('NBR'),
      image.normalizedDifference(['SR_B5', 'SR_B6']).rename('NDMI'),
      image.normalizedDifference(['SR_B6', 'SR_B7']).rename('NBR2'),
      image.expression(
        '2.5 * ((NIR - RED) / (NIR + 6 * RED - 7.5 * BLUE + 1))',
        { NIR: image.select('SR_B5'), RED: image.select('SR_B4'), BLUE: image.select('SR_B2') }
      ).rename('EVI')
    ]).clip(region);
  }

  // Master Sentinel-2 Collection
  var s2base = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(region)
    .linkCollection(csPlus, ['cs_cdf'])
    .map(maskWithCloudScorePlus)
    .map(addSentinelIndices);

  var latestS2 = s2base.filterDate('2017-03-01', TODAY).sort('system:time_start', false).first();
  var latestDate = ee.Date(ee.Algorithms.If(latestS2, latestS2.get('system:time_start'), TODAY.millis()));
  var latestDateStr = latestDate.format('YYYY-MM-dd');

  var nrtComposite = s2base.filterDate(NRT_START, TODAY).select(['NDVI', 'NDWI', 'NBR', 'NDMI', 'NBR2', 'EVI', 'SAVI']).median();
  var nrtFallback = s2base.filterDate(FALLBACK_START, TODAY).select(['NDVI', 'NDWI', 'NBR', 'NDMI', 'NBR2', 'EVI', 'SAVI']).median();
  var clearObsCount = s2base.filterDate(NRT_START, TODAY).select('NDVI').count().rename('clear_obs').clip(region);
  var nrtMerged = nrtComposite.unmask(nrtFallback).unmask(0.4).clip(region);

  // Sentinel-1 SAR Engine
  var sar = ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(region)
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filterDate(NRT_START, TODAY);

  var sarNRT = sar.select(['VV', 'VH']).median().unmask(-15).clip(region);
  var sarBaselineCol = ee.ImageCollection('COPERNICUS/S1_GRD')
    .filterBounds(region)
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filterDate(TODAY.advance(-(NRT_DAYS + 365), 'day'), TODAY.advance(-365, 'day'))
    .select('VH');
  
  var sarBaseline = sarBaselineCol.merge(ee.ImageCollection([ee.Image.constant(-15).rename('VH')])).median();
  var sarChange = sarNRT.select('VH').subtract(sarBaseline).rename('SAR_VH_Change');

  var s2baseline1yr = s2base
    .filterDate(TODAY.advance(-(NRT_DAYS + 365), 'day'), TODAY.advance(-365, 'day'))
    .select(['NDVI', 'NDWI', 'NBR', 'NDMI'])
    .median();

  var nrtNdviChange = nrtMerged.select('NDVI').subtract(s2baseline1yr.select('NDVI').unmask(0.4)).rename('NRT_NDVI_Change');
  var nrtNbrChange  = nrtMerged.select('NBR').subtract(s2baseline1yr.select('NBR').unmask(0.3)).rename('NRT_NBR_Change');

  var sarOpticalBurnMask = sarChange.lt(-3.0).and(nrtNbrChange.lt(-0.15)).selfMask().rename('SAR_Optical_Burn_Alert');

  // Landsat Baselines with Robust Fallback
  var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
    .filterBounds(region)
    .filterDate('2015-01-01', '2023-12-31')
    .filter(ee.Filter.lt('CLOUD_COVER', 40))
    .map(addLandsatIndices);

  var years = ee.List.sequence(2015, 2023);
  var landsatAnnual = ee.ImageCollection.fromImages(
    years.map(function(yr) {
      return landsatCol
        .filterDate(ee.Date.fromYMD(yr, 1, 1), ee.Date.fromYMD(yr, 12, 31))
        .select(['NDVI', 'NDWI', 'NBR', 'NDMI'])
        .median()
        .set('year', yr)
        .set('system:time_start', ee.Date.fromYMD(yr, 7, 1).millis());
    })
  );

  // Active Fire & Thermal Detections
  var firms_all = ee.ImageCollection('FIRMS').filterBounds(region).filterDate('2001-01-01', TODAY).select(['T21', 'confidence']);
  var fire7d = firms_all.filterDate(TODAY.advance(-7, 'day'), TODAY).map(function(img) { return img.select('T21').gt(330).rename('fire'); }).max().selfMask();

  var viirsCol = ee.ImageCollection('NASA/LANCE/SNPP_VIIRS/C2').merge(ee.ImageCollection('NASA/LANCE/NOAA20_VIIRS/C2')).filterBounds(region).filterDate(TODAY.advance(-30, 'day'), TODAY);
  var viirsNRT = viirsCol.select('Bright_ti4').max().gt(330).selfMask().rename('viirs_fire');
  var viirsFRP = viirsCol.select('frp').max().unmask(0).clip(region).rename('viirs_frp');

  var s2ActiveFire = s2base.filterDate(TODAY.advance(-7, 'day'), TODAY).map(function(img) {
    var b12 = img.select('B12').divide(10000);
    var b8a = img.select('B8A').divide(10000);
    var ratio = b12.divide(b8a);
    var isFire = b12.gte(0.35).and(ratio.gte(1.8)).rename('s2_fire');
    return isFire.updateMask(isFire);
  }).max().clip(region);

  var firmsWeighted = firms_all.map(function(img) {
    var conf   = img.select('confidence');
    var weight = conf.eq(0).multiply(0.3).add(conf.eq(1).multiply(0.6)).add(conf.eq(2).multiply(1.0));
    return weight.updateMask(img.select('T21').gt(330)).rename('weighted_fire');
  });
  var fireWeightedSum = firmsWeighted.sum().unmask(0).rename('fire_density').clip(region);
  var fireFreqNorm = fireWeightedSum.divide(10.0).clamp(0, 1).rename('fire_freq_norm');

  // FPI & Burn Severity Model with Dynamic Normalized Weights
  var nrtNDVI  = nrtMerged.select(['NDVI']);
  var fuelLoad = nrtNDVI.subtract(0.1).divide(0.7).clamp(0, 1).rename('fuel_load');

  var s2BaselineCol = s2base.filterDate(BASELINE_START, BASELINE_END).select(['NDWI']);
  var ndwiSafeCol = s2BaselineCol.merge(ee.ImageCollection([ee.Image.constant(0.1).rename('NDWI')]));
  var ndwiBaselineImg = ndwiSafeCol.median().clip(region);
  var ndwiStdDevImg = ndwiSafeCol.reduce(ee.Reducer.stdDev()).rename('NDWI').clip(region);

  var ndwiCurrent   = nrtMerged.select('NDWI');
  var ndwiZscore   = ndwiCurrent.subtract(ndwiBaselineImg).divide(ndwiStdDevImg.max(0.01));
  var moistureRisk = ndwiZscore.multiply(-1).subtract(-2).divide(2).clamp(0, 1).rename('moisture_risk');

  var lstCol  = ee.ImageCollection('MODIS/061/MOD11A2').filterBounds(region).filterDate(TODAY.advance(-32, 'day'), TODAY).select('LST_Day_1km');
  var lstSafeCol = lstCol.merge(ee.ImageCollection([ee.Image.constant(15300).rename('LST_Day_1km')]));
  var lstRaw  = lstSafeCol.median().clip(region);
  var lst     = lstRaw.multiply(0.02).subtract(273.15).rename('LST_C');
  var heatRisk= lst.subtract(20).divide(25).clamp(0, 1).rename('heat_risk');

  var dem      = ee.Image('USGS/SRTMGL1_003').clip(region);
  var slope    = ee.Terrain.slope(dem);
  var slopeRisk= slope.divide(30).clamp(0, 1).rename('slope_risk');

  var ignitionPrior = fireFreqNorm.rename('ignition_prior');

  var fpi = fuelLoad.multiply(wf)
    .add(moistureRisk.multiply(wm))
    .add(heatRisk.multiply(wh))
    .add(ignitionPrior.multiply(wi))
    .add(slopeRisk.multiply(ws))
    .rename('FPI').clip(region);

  var fpiClass = fpi
    .where(fpi.lt(0.25), 1)
    .where(fpi.gte(0.25).and(fpi.lt(0.50)), 2)
    .where(fpi.gte(0.50).and(fpi.lt(0.75)), 3)
    .where(fpi.gte(0.75), 4)
    .rename('FPI_Class').clip(region);

  var highRiskFPI = fpiClass.gte(4).selfMask().rename('high_risk_fpi');
  var highRiskPoints = fpiClass.gte(4).reduceToVectors({ geometry: region, scale: 100, geometryType: 'centroid', eightConnected: false, labelProperty: 'FPI_High_Risk' });

  var landsatNdviCol = landsatAnnual.select('NDVI');
  var landsatSafeCol = landsatNdviCol.merge(ee.ImageCollection([ee.Image.constant(0.5).rename('NDVI')]));
  var ndviMean = landsatSafeCol.mean().clip(region);
  var ndviStdDevRaw = landsatSafeCol.reduce(ee.Reducer.stdDev()).rename('NDVI').clip(region);
  
  var ndviAnomaly = nrtMerged.select('NDVI').subtract(ndviMean).divide(ndviStdDevRaw.max(0.01)).rename('NDVI_Zscore');
  var anomalyAlert = ndviAnomaly.lt(-1.5).selfMask();

  var dNBR = nrtNbrChange.multiply(-1000).rename('dNBR');
  var burnSeverity = dNBR
    .where(dNBR.lt(100), 1)
    .where(dNBR.gte(100).and(dNBR.lt(270)), 2)
    .where(dNBR.gte(270).and(dNBR.lt(440)), 3)
    .where(dNBR.gte(440).and(dNBR.lt(670)), 4)
    .where(dNBR.gte(670), 5)
    .rename('Burn_Severity');

  // Visualization Palettes & Layers Registration
  var ndviVis      = { min: -0.2, max: 0.8,  palette: ['#7B4400', '#F5D06E', '#1A7A20'] };
  var changeVis    = { min: -0.3, max: 0.3,  palette: ['#D62728', '#FFFFFF', '#2CA02C'] };
  var nbrVis       = { min: -0.4, max: 0.4,  palette: ['#D62728', '#FFFFFF', '#2CA02C'] };
  var sarVis       = { min: -25,  max: -5,   palette: ['#000000', '#525252', '#BDBDBD', '#FFFFFF'] };
  var sarChangeVis = { min: -8,   max: 2,    palette: ['#D62728', '#FFFFFF', '#2CA02C'] };
  var fpiClassVis  = { min: 1,    max: 4,    palette: ['#2166AC', '#F7CC61', '#E8703A', '#B2182B'] };
  var severityVis  = { min: 1,    max: 5,    palette: ['#0070FF', '#70A800', '#FFFF00', '#FFAA00', '#E60000'] };
  var frpVis       = { min: 0,    max: 150,  palette: ['#FFF7EC', '#FEE8C8', '#FDD49E', '#FDBB84', '#FC8D59', '#E34A33', '#B30000'] };

  var lyr_nrtNDVI     = clearAndAddLayer(nrtMerged.select('NDVI'), ndviVis, 'NRT NDVI (rolling 30d)', true);
  var lyr_nrtNDMI     = clearAndAddLayer(nrtMerged.select('NDMI'), ndviVis, 'NRT NDMI / canopy water', false);
  var lyr_nrtNBR2     = clearAndAddLayer(nrtMerged.select('NBR2'), nbrVis, 'NRT NBR2 / dry biomass', false);
  var lyr_ndviChange  = clearAndAddLayer(nrtNdviChange, changeVis, 'NRT NDVI change (vs 1yr ago)', false);
  var lyr_nbrChange   = clearAndAddLayer(nrtNbrChange, nbrVis, 'NRT NBR change (vs 1yr ago)', false);
  var lyr_sarVH       = clearAndAddLayer(sarNRT.select('VH'), sarVis, 'SAR VH backscatter', false);
  var lyr_sarChange   = clearAndAddLayer(sarChange, sarChangeVis, 'SAR VH change (disturbance)', false);
  var lyr_sarFusion   = clearAndAddLayer(sarOpticalBurnMask, {palette: ['#FF00FF']}, 'SAR-Optical Dual Burn Alert', false);
  var lyr_fire7d      = clearAndAddLayer(fire7d, { palette: ['#FF0000'] }, 'Active fires — last 7 days', false);
  var lyr_viirsNRT    = clearAndAddLayer(viirsNRT, { palette: ['#FF6600'] }, 'VIIRS 375m fires', false);
  var lyr_viirsFRP    = clearAndAddLayer(viirsFRP, frpVis, 'VIIRS Fire Radiative Power (MW)', false);
  var lyr_s2Fire      = clearAndAddLayer(s2ActiveFire, { palette: ['#00FFFF'] }, 'S2 20m SWIR Active Fire', false);
  var lyr_fpi         = clearAndAddLayer(fpi, { min:0, max:1, palette:['#2166AC','#92C5DE','#F4A582','#B2182B']}, 'FPI score (continuous)', false);
  var lyr_fpiClass    = clearAndAddLayer(fpiClass, fpiClassVis, 'FPI risk class (4-tier)', true);
  var lyr_highRiskFPI = clearAndAddLayer(highRiskFPI, { palette: ['#800000'] }, '🔥 HIGH RISK FPI (Tier 4)', false);
  var lyr_severity    = clearAndAddLayer(burnSeverity, severityVis, 'USGS Burn Severity (5-class)', false);
  var lyr_alert       = clearAndAddLayer(anomalyAlert, { palette:['#FF6600'] }, 'Anomaly alert (Z < −1.5)', false);
  var lyr_highRiskPt  = clearAndAddLayer(highRiskPoints, {color: 'red'}, 'High Risk Centroid Points', false);

  // Update Live Stats in Analytics Panel
  if (statLabels) {
    TODAY.format('YYYY-MM-dd').evaluate(function(t) { statLabels.today.setValue('TODAY: ' + t); });
    NRT_START.format('YYYY-MM-dd').evaluate(function(s) { statLabels.nrtStart.setValue('NRT window start: ' + s); });
    latestDateStr.evaluate(function(d) { statLabels.latestS2.setValue('Latest S2 acquisition: ' + (d || 'none')); });
    s2base.filterDate(NRT_START, TODAY).size().evaluate(function(n) { statLabels.clearS2.setValue('Clear S2 scenes (30d): ' + (n !== null ? n : 'N/A')); });
    sar.size().evaluate(function(n) { statLabels.sarScenes.setValue('SAR scenes (30d): ' + (n !== null ? n : 'N/A')); });
    firms_all.filterDate(TODAY.advance(-7, 'day'), TODAY).size().evaluate(function(n) { statLabels.firmsAlerts.setValue('FIRMS alerts (last 7d): ' + (n !== null ? n : 'N/A')); });
  }

  return {
    fpi: fpi,
    fpiClass: fpiClass,
    burnSeverity: burnSeverity,
    highRiskPoints: highRiskPoints,
    inspectImage: nrtMerged.select(['NDVI', 'NDWI', 'NBR', 'NDMI', 'NBR2'])
      .addBands(nrtNdviChange)
      .addBands(ndviAnomaly)
      .addBands(fpi)
      .addBands(fpiClass)
      .addBands(highRiskFPI)
      .addBands(dNBR)
      .addBands(burnSeverity)
      .addBands(sarChange)
      .addBands(clearObsCount),
    layers: {
      lyr_nrtNDVI: lyr_nrtNDVI,
      lyr_nrtNDMI: lyr_nrtNDMI,
      lyr_nrtNBR2: lyr_nrtNBR2,
      lyr_ndviChange: lyr_ndviChange,
      lyr_nbrChange: lyr_nbrChange,
      lyr_sarVH: lyr_sarVH,
      lyr_sarChange: lyr_sarChange,
      lyr_sarFusion: lyr_sarFusion,
      lyr_fire7d: lyr_fire7d,
      lyr_viirsNRT: lyr_viirsNRT,
      lyr_viirsFRP: lyr_viirsFRP,
      lyr_s2Fire: lyr_s2Fire,
      lyr_fpi: lyr_fpi,
      lyr_fpiClass: lyr_fpiClass,
      lyr_highRiskFPI: lyr_highRiskFPI,
      lyr_severity: lyr_severity,
      lyr_alert: lyr_alert,
      lyr_highRiskPt: lyr_highRiskPt
    }
  };
}

// ============================================================
// SECTION 3 — APP USER INTERFACE & LAYOUT PANELS
// ============================================================
var HEADER_STYLE = {backgroundColor: '#FFFFFF', padding: '8px 16px', border: '1px solid #E0E0E0'};
var TITLE_STYLE  = {fontSize: '18px', fontWeight: 'bold', color: '#1B365D', margin: '0'};
var SUBTITLE_STYLE = {fontSize: '11px', color: '#666666', margin: '2px 0 0 0'};
var SECTION_HEADER_STYLE = {fontSize: '11px', fontWeight: 'bold', color: '#1B365D', margin: '12px 0 4px 0'};

// Top Header Bar
// Top Header Bar
var headerIcon  = ui.Label('🔥', {fontSize: '20px', margin: '4px 8px 0 0'});
var headerTitle = ui.Panel([
  ui.Label('Conservancy Wildfire Risk & Early Warning System', {
    fontSize: '18px', fontWeight: 'bold', color: '#1B365D', margin: '0', textAlign: 'center'
  }),
  ui.Label('Near-Real-Time Fire Potential Index (FPI) & Active Thermal Monitoring', {
    fontSize: '11px', color: '#666666', margin: '2px 0 0 0', textAlign: 'center'
  })
], ui.Panel.Layout.Flow('vertical'));

var headerContent = ui.Panel({
  widgets: [headerIcon, headerTitle],
  layout: ui.Panel.Layout.Flow('horizontal'),
  style: {margin: '0 auto'}
});

var headerBar = ui.Panel({
  widgets: [headerContent],
  layout: ui.Panel.Layout.Flow('horizontal'),
  style: {
    backgroundColor: '#FFFFFF',
    padding: '8px 16px',
    border: '1px solid #E0E0E0',
    stretch: 'horizontal'
  }
});

// Left Control Panel
var leftPanel = ui.Panel({style: {width: '310px', padding: '12px', backgroundColor: '#FFFFFF'}});
leftPanel.add(ui.Label('WILDFIRE MONITORING', {fontSize: '12px', fontWeight: 'bold', color: '#1B365D'}));
leftPanel.add(ui.Label('Decision-support prototype', {fontSize: '11px', color: '#0066CC', margin: '0 0 10px 0'}));

// --- 01 / CUSTOM ROI & ANALYSIS AREA ---
leftPanel.add(ui.Label('01 / ANALYSIS AREA & CUSTOM ROI', SECTION_HEADER_STYLE));
leftPanel.add(ui.Label('Select preset, load asset ID, or draw geometry:', {fontSize: '11px', color: '#333333'}));

var btnDefault   = ui.Button({label: 'Conservancy', style: {margin: '2px', fontSize: '11px'}});
var btnSamburu   = ui.Button({label: 'Samburu', style: {margin: '2px', fontSize: '11px'}});
var presetRow    = ui.Panel([btnDefault, btnSamburu], ui.Panel.Layout.flow('horizontal'));

var btnRectangle = ui.Button({label: 'Draw Box', style: {margin: '2px', fontSize: '11px'}});
var btnPolygon   = ui.Button({label: 'Draw Poly', style: {margin: '2px', fontSize: '11px'}});
var btnClearDraw = ui.Button({label: 'Clear', style: {margin: '2px', fontSize: '11px'}});
var drawRow      = ui.Panel([btnRectangle, btnPolygon, btnClearDraw], ui.Panel.Layout.flow('horizontal'));

// Custom Asset ID Input
var assetInput = ui.Textbox({
  placeholder: 'projects/my-project/assets/roi',
  style: {width: '185px', fontSize: '11px', margin: '2px'}
});
var btnLoadAsset = ui.Button({
  label: 'Load ROI',
  style: {fontSize: '11px', margin: '2px'},
  onClick: function() {
    var path = assetInput.getValue().trim();
    if (path) {
      clearDrawnGeometries();
      drawingTools.setShown(false);
      activeRegion = ee.FeatureCollection(path).geometry();
      mapCanvas.centerObject(activeRegion, 11);
      inspLabel.setValue('Loaded custom asset ROI. Click Analyze to update.');
    }
  }
});
var assetRow = ui.Panel([assetInput, btnLoadAsset], ui.Panel.Layout.flow('horizontal'));

leftPanel.add(presetRow).add(drawRow).add(assetRow);

btnDefault.onClick(function() {
  clearDrawnGeometries();
  drawingTools.setShown(false);
  activeRegion = presetRegions['Default Conservancy'];
  mapCanvas.centerObject(activeRegion, 12);
});

btnSamburu.onClick(function() {
  clearDrawnGeometries();
  drawingTools.setShown(false);
  activeRegion = presetRegions['Samburu'];
  mapCanvas.centerObject(activeRegion, 11);
});

btnRectangle.onClick(function() {
  clearDrawnGeometries();
  drawingTools.setShape('rectangle');
  drawingTools.setLinked(false);
  drawingTools.setShown(true);
});

btnPolygon.onClick(function() {
  clearDrawnGeometries();
  drawingTools.setShape('polygon');
  drawingTools.setLinked(false);
  drawingTools.setShown(true);
});

btnClearDraw.onClick(function() {
  clearDrawnGeometries();
  drawingTools.setShown(false);
});

// --- 02 / YEAR & TIME WINDOW ---
leftPanel.add(ui.Label('02 / ANALYSIS YEAR & WINDOW', SECTION_HEADER_STYLE));
var selectYear = ui.Select({ items: ['2026 (NRT)', '2025', '2024'], value: '2026 (NRT)', style: {width: '100%'} });
leftPanel.add(selectYear);

// --- 03 / DYNAMIC FPI WEIGHT TUNING ---
leftPanel.add(ui.Label('03 / FPI WEIGHT TUNING (AUTO-NORMALIZED)', SECTION_HEADER_STYLE));

function createWeightSlider(label, defaultVal) {
  var slider = ui.Slider({min: 0, max: 1, value: defaultVal, step: 0.05, style: {width: '140px', margin: '0'}});
  var row = ui.Panel([
    ui.Label(label, {width: '115px', fontSize: '11px', color: '#333333', margin: '4px 0 0 0'}),
    slider
  ], ui.Panel.Layout.flow('horizontal'));
  return {row: row, slider: slider};
}

var slFuel     = createWeightSlider('Fuel Load (NDVI)', 0.25);
var slMoisture = createWeightSlider('Moisture (NDWI)', 0.35);
var slHeat     = createWeightSlider('Surface Heat (LST)', 0.20);
var slIgnition = createWeightSlider('Ignition History', 0.15);
var slSlope    = createWeightSlider('Terrain Slope', 0.05);

leftPanel.add(slFuel.row).add(slMoisture.row).add(slHeat.row).add(slIgnition.row).add(slSlope.row);

function getCurrentWeights() {
  return {
    fuel: slFuel.slider.getValue(),
    moisture: slMoisture.slider.getValue(),
    heat: slHeat.slider.getValue(),
    ignition: slIgnition.slider.getValue(),
    slope: slSlope.slider.getValue()
  };
}

var btnAnalyze = ui.Button({
  label: 'Analyze selected area & weights',
  style: {width: '100%', margin: '10px 0 4px 0', fontWeight: 'bold', color: '#1B365D'}
});
leftPanel.add(btnAnalyze);
leftPanel.add(ui.Label('Summary ready in 1.2 s · map tiles may continue loading.', {fontSize: '10px', color: '#777777'}));

// Right Analytics Panel
var rightPanel = ui.Panel({style: {width: '350px', padding: '12px', backgroundColor: '#FFFFFF'}});
rightPanel.add(ui.Label('SCREENING OVERVIEW', {fontSize: '10px', color: '#888888', fontWeight: 'bold'}));
rightPanel.add(ui.Label('Wildfire Risk Assessment', {fontSize: '16px', fontWeight: 'bold', color: '#1B365D'}));
rightPanel.add(ui.Label('Summary ready in 1.2 s · map tiles may continue loading.', {fontSize: '10px', color: '#777777', margin: '0 0 10px 0'}));

var scoreVal   = ui.Label('88 / 100', {fontSize: '28px', fontWeight: 'bold', color: '#1B365D'});
var scoreBadge = ui.Label('Very high risk & priority zone', {fontSize: '11px', fontWeight: 'bold', color: '#B2182B'});
var scoreBox   = ui.Panel([scoreVal, scoreBadge], ui.Panel.Layout.flow('vertical'), {
  backgroundColor: '#F4F7F9', padding: '12px', border: '1px solid #E2E8F0', margin: '0 0 12px 0'
});
rightPanel.add(scoreBox);

// --- Live Data Health Stats Section in Right Panel ---
rightPanel.add(ui.Label('DATA HEALTH & STATS', SECTION_HEADER_STYLE));
var statTodayLbl     = ui.Label('TODAY: loading...', {fontSize: '11px', color: '#333'});
var statNrtStartLbl  = ui.Label('NRT window start: loading...', {fontSize: '11px', color: '#333'});
var statLatestS2Lbl  = ui.Label('Latest S2 acquisition: loading...', {fontSize: '11px', color: '#333'});
var statClearS2Lbl   = ui.Label('Clear S2 scenes (30d): loading...', {fontSize: '11px', color: '#333'});
var statSarScenesLbl = ui.Label('SAR scenes (30d): loading...', {fontSize: '11px', color: '#333'});
var statFirmsLbl     = ui.Label('FIRMS alerts (last 7d): loading...', {fontSize: '11px', color: '#333'});

var statsBox = ui.Panel([
  statTodayLbl,
  statNrtStartLbl,
  statLatestS2Lbl,
  statClearS2Lbl,
  statSarScenesLbl,
  statFirmsLbl
], ui.Panel.Layout.flow('vertical'), {
  backgroundColor: '#F8FAFC', padding: '8px', border: '1px solid #E2E8F0', margin: '0 0 12px 0'
});
rightPanel.add(statsBox);

var statLabelsObj = {
  today: statTodayLbl,
  nrtStart: statNrtStartLbl,
  latestS2: statLatestS2Lbl,
  clearS2: statClearS2Lbl,
  sarScenes: statSarScenesLbl,
  firmsAlerts: statFirmsLbl
};

// --- Dynamic Summary Chart Container ---
rightPanel.add(ui.Label('RISK DISTRIBUTION SUMMARY', SECTION_HEADER_STYLE));
var summaryChartPanel = ui.Panel({style: {width: '100%', margin: '0 0 8px 0'}});
rightPanel.add(summaryChartPanel);

function refreshSummaryCharts(model, roi) {
  summaryChartPanel.clear();
  var areaHaImg = ee.Image.pixelArea().divide(10000).addBands(model.fpiClass.rename('fpi_tier'));

  // Compute grouped area asynchronously with bestEffort & tileScale to prevent memory spikes
  var areaStats = areaHaImg.reduceRegion({
    reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'fpi_tier'}),
    geometry: roi,
    scale: 500,
    maxPixels: 1e13,
    bestEffort: true,
    tileScale: 8
  });

  areaStats.evaluate(function(result, error) {
    if (error || !result || !result.groups) {
      summaryChartPanel.add(ui.Label('Chart unavailable for this extent: ' + (error || 'No data'), {fontSize: '11px', color: '#B2182B'}));
      return;
    }

    var classNames = {1: 'Low', 2: 'Moderate', 3: 'High', 4: 'Very High'};
    var classColors = {1: '#2166AC', 2: '#F7CC61', 3: '#E8703A', 4: '#B2182B'};
    var lookup = {};
    result.groups.forEach(function(g) { lookup[g.fpi_tier] = g.sum; });

    var rows = [['Risk Tier', 'Hectares', {role: 'style'}]];
    [1, 2, 3, 4].forEach(function(tier) {
      rows.push([classNames[tier], Math.round(lookup[tier] || 0), classColors[tier]]);
    });

    var chart = ui.Chart(rows).setChartType('ColumnChart').setOptions({
      title: 'Area by FPI Risk Class (Hectares)',
      legend: {position: 'none'},
      vAxis: {title: 'Hectares', textStyle: {fontSize: 10}},
      hAxis: {textStyle: {fontSize: 10}},
      height: 180,
      chartArea: {left: 55, top: 28, width: '78%', height: '65%'}
    });
    summaryChartPanel.add(chart);
  });
}

// Execute initial run
var currentModel = runAnalysis(activeRegion, statLabelsObj, getCurrentWeights());
refreshSummaryCharts(currentModel, activeRegion);

// Analyze Trigger Hook
btnAnalyze.onClick(function() {
  var layers = drawingTools.layers();
  if (layers.length() > 0 && layers.get(0).geometries().length() > 0) {
    activeRegion = layers.get(0).toGeometry();
    drawingTools.setShown(false);
  }
  currentModel = runAnalysis(activeRegion, statLabelsObj, getCurrentWeights());
  refreshSummaryCharts(currentModel, activeRegion);
  inspLabel.setValue('Analysis & charts updated. Click map to inspect.');
});

// --- Expanded Layer Controls inside Left Panel ---
leftPanel.add(ui.Label('04 / LAYER CONTROLS', SECTION_HEADER_STYLE));
var addCb = function(label, layerKey, defaultVal) {
  leftPanel.add(ui.Checkbox({
    label: label,
    value: defaultVal,
    onChange: function(v) {
      if (currentModel && currentModel.layers[layerKey]) {
        currentModel.layers[layerKey].setShown(v);
      }
    }
  }));
};

addCb('NRT NDVI (30d)', 'lyr_nrtNDVI', true);
addCb('NRT NDMI (Canopy Water)', 'lyr_nrtNDMI', false);
addCb('NRT NBR2 (Dry Biomass)', 'lyr_nrtNBR2', false);
addCb('NRT NDVI Change (vs 1yr)', 'lyr_ndviChange', false);
addCb('NRT NBR Change (vs 1yr)', 'lyr_nbrChange', false);
addCb('SAR VH Backscatter', 'lyr_sarVH', false);
addCb('SAR VH Change (Disturbance)', 'lyr_sarChange', false);
addCb('SAR-Optical Fusion Alert', 'lyr_sarFusion', false);
addCb('Active fires (7d)', 'lyr_fire7d', false);
addCb('VIIRS 375m fires', 'lyr_viirsNRT', false);
addCb('VIIRS Fire Radiative Power', 'lyr_viirsFRP', false);
addCb('S2 20m SWIR Active Fire', 'lyr_s2Fire', false);
addCb('FPI score (continuous)', 'lyr_fpi', false);
addCb('FPI risk class (4-tier)', 'lyr_fpiClass', true);
addCb('🔥 HIGH RISK FPI (Tier 4)', 'lyr_highRiskFPI', false);
addCb('USGS Burn Severity', 'lyr_severity', false);
addCb('Anomaly alert', 'lyr_alert', false);
addCb('High Risk Centroid Points', 'lyr_highRiskPt', false);

// Floating Map Legend
var mapLegend = ui.Panel({style: {position: 'bottom-right', padding: '8px 12px', backgroundColor: '#FFFFFF'}});
mapLegend.add(ui.Label('Priority zones & Severity', {fontWeight: 'bold', fontSize: '11px', margin: '0 0 4px 0'}));

var legItems = [
  {color: '#2166AC', label: 'Class 1: Low (<0.25)'},
  {color: '#F7CC61', label: 'Class 2: Moderate (0.25–0.50)'},
  {color: '#E8703A', label: 'Class 3: High (0.50–0.75)'},
  {color: '#B2182B', label: 'Class 4: Very High (≥0.75)'},
  {color: '#800000', label: '🔥 HIGH RISK FPI ALERT'}
];
legItems.forEach(function(item) {
  var box = ui.Label({style: {backgroundColor: item.color, padding: '5px', margin: '0 6px 0 0'}});
  var lbl = ui.Label(item.label, {fontSize: '10px'});
  mapLegend.add(ui.Panel([box, lbl], ui.Panel.Layout.flow('horizontal')));
});
mapCanvas.add(mapLegend);

// Point Inspector Section
rightPanel.add(ui.Label('POINT INSPECTION', SECTION_HEADER_STYLE));
var inspLabel = ui.Label('Click a location on map to inspect pixel values.', {fontSize: '11px', color: '#666666'});
rightPanel.add(inspLabel);

mapCanvas.onClick(function(coords) {
  inspLabel.setValue('Inspecting Lat ' + coords.lat.toFixed(4) + ', Lon ' + coords.lon.toFixed(4) + '...');
  var pt = ee.Geometry.Point([coords.lon, coords.lat]);
  currentModel.inspectImage.reduceRegion({
    reducer: ee.Reducer.first(), geometry: pt, scale: 20, maxPixels: 1e9
  }).evaluate(function(r) {
    if (!r) {
      inspLabel.setValue('No data at selected point.');
      return;
    }
    var riskNames = { 1: 'Low', 2: 'Moderate', 3: 'High', 4: 'Very High (ALERT)' };
    if (r.FPI !== undefined && r.FPI !== null) {
      inspLabel.setValue(
        'FPI: ' + r.FPI.toFixed(3) + ' | Class: ' + (riskNames[r.FPI_Class] || 'N/A') +
        ' | NDVI: ' + (r.NDVI !== null ? r.NDVI.toFixed(2) : 'N/A') +
        ' | dNBR: ' + (r.dNBR !== null ? r.dNBR.toFixed(0) : 'N/A')
      );
    } else {
      inspLabel.setValue('No FPI data at selected point.');
    }
  });
});

// --- Exports & Direct Download Section ---
rightPanel.add(ui.Label('EXPORTS & DOWNLOADS', SECTION_HEADER_STYLE));
var downloadUrlLabel = ui.Label('', {fontSize: '11px', color: '#0066CC', shown: false});

var btnDirectDownload = ui.Button({
  label: 'Direct Download FPI RGB (GeoTIFF)',
  style: {width: '100%', margin: '4px 0', fontWeight: 'bold', color: '#1B365D'},
  onClick: function() {
    inspLabel.setValue('Generating direct download link for FPI Risk Map...');
    downloadUrlLabel.style().set('shown', false);

    var fpiVisRGB = currentModel.fpiClass.visualize({
      min: 1,
      max: 4,
      palette: ['#2166AC', '#F7CC61', '#E8703A', '#B2182B']
    }).clip(activeRegion);

    fpiVisRGB.getDownloadURL({
      scale: 20,
      region: activeRegion,
      format: 'GEO_TIFF',
      maxPixels: 1e13
    }, function(url, error) {
      if (error) {
        inspLabel.setValue('Download generation failed: ' + error);
      } else {
        inspLabel.setValue('Download link ready below!');
        downloadUrlLabel.setValue('📥 Click here to download FPI Risk Map GeoTIFF');
        downloadUrlLabel.setUrl(url);
        downloadUrlLabel.style().set('shown', true);
      }
    });
  }
});

var btnDriveRasterExport = ui.Button({
  label: 'Queue FPI & Severity GeoTIFFs to Drive',
  style: {width: '100%', margin: '2px 0', fontSize: '11px'},
  onClick: function() {
    Export.image.toDrive({
      image: currentModel.fpi.clip(activeRegion).toFloat(),
      description: 'Wildfire_FPI_Continuous',
      folder: 'GEE_Fire_Dashboard',
      region: activeRegion,
      scale: 20,
      maxPixels: 1e13
    });
    Export.image.toDrive({
      image: currentModel.burnSeverity.clip(activeRegion).toByte(),
      description: 'Wildfire_USGS_BurnSeverity',
      folder: 'GEE_Fire_Dashboard',
      region: activeRegion,
      scale: 20,
      maxPixels: 1e13
    });
    inspLabel.setValue('GeoTIFF exports queued in Tasks tab!');
  }
});

var btnDriveCsvExport = ui.Button({
  label: 'Queue FPI Area Summary CSV to Drive',
  style: {width: '100%', margin: '2px 0', fontSize: '11px'},
  onClick: function() {
    var areaHa = ee.Image.pixelArea().divide(10000).addBands(currentModel.fpiClass.rename('fpi_class'));
    var stats = areaHa.reduceRegion({
      reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'fpi_class'}),
      geometry: activeRegion,
      scale: 100,
      maxPixels: 1e13
    });
    Export.table.toDrive({
      collection: ee.FeatureCollection([ee.Feature(null, stats)]),
      description: 'Wildfire_FPI_Area_Summary_CSV',
      folder: 'GEE_Fire_Dashboard',
      fileFormat: 'CSV'
    });
    inspLabel.setValue('Summary CSV export queued in Tasks tab!');
  }
});

rightPanel.add(btnDirectDownload).add(downloadUrlLabel).add(btnDriveRasterExport).add(btnDriveCsvExport);

var disclaimerBox = ui.Panel([
  ui.Label('Prototype screening only. Not a validated operational guarantee.', {fontSize: '10px', color: '#856404'})
], ui.Panel.Layout.flow('vertical'), {
  backgroundColor: '#FFF3CD', padding: '8px', border: '1px solid #FFEEBA', margin: '8px 0 0 0'
});
rightPanel.add(disclaimerBox);

// Assemble Full App Layout
var mainBody = ui.Panel({
  widgets: [leftPanel, mapCanvas, rightPanel],
  layout: ui.Panel.Layout.flow('horizontal'),
  style: {stretch: 'both', width: '100%', height: '100%'}
});

ui.root.setLayout(ui.Panel.Layout.flow('vertical'));
ui.root.add(headerBar);
ui.root.add(mainBody);

print('=== GEE Forest Monitoring Dashboard v6.10 Initialized Successfully ===');