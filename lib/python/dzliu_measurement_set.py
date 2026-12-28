# -*- coding: utf-8 -*-
# 
"""Measurement Set (MS) helpers for ALMA visibility calibration.

Notes
-----
Functions in this code must be run inside CASA.  They use the CASA
``tb`` tool, whose behaviour differs between CASA versions:

* CASA <= 4.7: ``tb.open()`` returns a bool and operates on a single
  global table; ``tb.getcol()`` / ``tb.getcell()`` act on that table.
* CASA >= 5.0: ``tb.open()`` returns a table object.

``get_ms_meta`` therefore uses only the global-table API (``tb.open``,
``tb.nrows``, ``tb.colnames``, ``tb.getcol``, ``tb.getcell``, ``tb.close``),
which works in both generations.  It also avoids numpy features missing
from the old CASA bundles (e.g. ``np.unique(..., axis=...)``).

The calibration role of a source is NOT stored in the SOURCE table.
In an ALMA MS imported from ASDM it is encoded in the STATE table:
``OBS_MODE`` strings such as
``'CALIBRATE_BANDPASS#ON_SOURCE,CALIBRATE_PHASE#ON_SOURCE,CALIBRATE_WVR#ON_SOURCE'``
or ``'OBSERVE_TARGET#ON_SOURCE'``.  ``get_ms_meta`` maps every scan to
its field/spw/state rows, then classifies each scan by the calibration
modes found in its STATE rows.

Functions
---------
- get_ms_meta : summarize a Measurement Set (sources, fields, spectral
  windows, scans, calibration roles) into a plain dict.

Last updates
------------
- 2026-12-28: first version, get_ms_meta

Example
-------
Example commands to run this code::

    import sys
    sys.path.append('/home/dzliu/Cloud/Github/a3cosmos/a3cosmos-alma-archive/bin')
    from dzliu_measurement_set import get_ms_meta
    ms_meta = get_ms_meta('my_dataset.ms')

"""
# 
from __future__ import print_function
import os
import numpy as np

# ``tb`` is a CASA built-in at the interactive shell / execfile level, but
# an imported module does not see the caller's globals.  Import it the
# same way the other bin/ scripts do (taskinit on CASA < 6, casatools
# on CASA >= 6).
try:
    from taskinit import tb
except ImportError:
    from casatools import table as tb


# OBS_MODE tokens (STATE table) that mark a scan as a calibrator scan.
# A scan's OBS_MODE is a comma-separated list; e.g. a bandpass scan is
# both CALIBRATE_BANDPASS and CALIBRATE_PHASE.
CAL_MODE_TOKENS = (
    'CALIBRATE_BANDPASS',
    'CALIBRATE_AMPLI',
    'CALIBRATE_PHASE',
    'CALIBRATE_SIDEBAND_RATIO',
    'CALIBRATE_ATMOSPHERE',
    'CALIBRATE_POINTING',
    'CALIBRATE_WVR',
)


def _first_scalar(arr):
    """First element of a (possibly length-1) array, as a Python scalar."""
    return np.ravel(arr)[0]


def _open_tb(path):
    """Open a table with the global tb API (CASA <= 4.7 and >= 5.0)."""
    ok = tb.open(path)
    if isinstance(ok, bool):
        if not ok:
            raise IOError('tb.open(%r) failed' % (path,))
    return ok


def _getcol(path, col):
    """Read one column of a sub-table, closing the table afterwards."""
    _open_tb(path)
    try:
        if col not in tb.colnames():
            raise KeyError('column %r not in %s' % (col, path))
        return tb.getcol(col)
    finally:
        tb.close()


def _getcol_rows(path, col):
    """Read one column row by row (safe for variable-length array columns)."""
    _open_tb(path)
    try:
        if col not in tb.colnames():
            raise KeyError('column %r not in %s' % (col, path))
        return [tb.getcell(col, i) for i in range(tb.nrows())]
    finally:
        tb.close()


def _obs_mode_role(obs_mode):
    """Classify one OBS_MODE string into a coarse role.

    Priority follows the usual ALMA calibration order: bandpass first,
    then amplitude (flux), then phase, then target.  Auxiliary modes
    (pointing, atmosphere, sideband ratio, WVR) are reported as-is
    under 'other' and do not override the main roles.
    """
    tokens = set()
    for part in str(obs_mode).split(','):
        for tok in part.split('#'):
            tok = tok.strip()
            if tok:
                tokens.add(tok)
    if 'CALIBRATE_BANDPASS' in tokens:
        return 'bandpass'
    if 'CALIBRATE_AMPLI' in tokens:
        return 'ampli'
    if 'CALIBRATE_PHASE' in tokens:
        return 'phase'
    if 'OBSERVE_TARGET' in tokens:
        return 'target'
    return 'other'


def get_ms_meta(vis, verbose=True):
    """Summarize a Measurement Set for visibility calibration.

    Parameters
    ----------
    vis : str
        Path to the Measurement Set (a directory).
    verbose : bool, optional
        Print a human-readable summary (default True).

    Returns
    -------
    dict
        Metadata with the following keys:

        ``vis``
            Path as given.
        ``nrows``, ``nantenna``, ``antenna_names``, ``antenna_ids``
            Main-table row count and antenna summary.
        ``nfield``, ``fields``
            Number of FIELD rows and a list of dicts, one per field:
            ``field_id``, ``name``, ``source_id``.
        ``nsource``, ``sources``
            Number of distinct SOURCE_ID values and a list of dicts,
            one per source: ``source_id``, ``name``.
        ``nspw``, ``spws``
            Number of rows in the SPECTRAL_WINDOW table and a list of
            dicts, one per row: ``spw_id``, ``name``, ``ref_frequency``
            (Hz), ``num_chan``, ``chan_width`` (Hz, first channel),
            ``total_bandwidth`` (Hz), ``net_sideband``, ``freq_min`` /
            ``freq_max`` (Hz, from CHAN_FREQ), ``in_data``
            (True if the spw is referenced by DATA_DESCRIPTION).
        ``used_spw_ids``
            Sorted spw ids actually present in the data.
        ``ndata_description``, ``data_descriptions``
            List of dicts: ``data_description_id``, ``spw_id``,
            ``pol_id``.
        ``npol``, ``pol_ids``, ``pol_num_corr``
            Polarization summary.
        ``nscan``, ``scans``
            Number of distinct SCAN_NUMBER values and a list of dicts,
            one per scan: ``scan``, ``field_ids``, ``field_names``,
            ``source_ids``, ``source_names``, ``spw_ids``,
            ``obs_modes`` (unique OBS_MODE strings of the scan),
            ``roles`` (coarse roles, e.g. ``['bandpass', 'phase']``),
            ``nrows``, ``start_time`` / ``end_time`` (seconds since
            2000-01-01, as stored in the TIME column).
        ``calibrators``
            Dict mapping a role to the calibrator sources that have a
            scan of that role: ``bandpass`` / ``ampli`` / ``phase`` /
            ``target`` / ``other``; each entry is a list of dicts with
            ``source_id``, ``name``, ``field_ids`` and ``scans``.

    Notes
    -----
    A scan may contain several fields and spws (e.g. a mosaic target
    scan).  Its role is the set of roles of all its STATE rows; a field
    is credited to the role of every scan that observes it, so the same
    source can appear under more than one role (common for a bandpass
    calibrator that is also used as a phase calibrator).

    The ALMA flux scale is anchored by the ``ampli`` calibrator(s)
    (e.g. Titan); ``bandpass`` and ``phase`` calibrators only need a
    stable spectrum / phase, not a known flux density.
    """
    if not os.path.isdir(vis):
        raise IOError('Measurement Set not found: %s' % (vis,))

    # --- observation ---------------------------------------------------
    obs = os.path.join(vis, 'OBSERVATION')
    meta = {'vis': vis}
    if os.path.isdir(obs):
        for col, key in (('PROJECT', 'project'), ('TELESCOPE_NAME', 'telescope')):
            try:
                meta[key] = str(_getcol(obs, col)[0])
            except Exception:
                pass
    else:
        meta['project'] = None
        meta['telescope'] = None

    # --- antenna -------------------------------------------------------
    ant = os.path.join(vis, 'ANTENNA')
    names = [str(x) for x in _getcol(ant, 'NAME')]
    meta['nantenna'] = len(names)
    meta['antenna_names'] = names
    meta['antenna_ids'] = list(range(len(names)))

    # --- field / source ------------------------------------------------
    fld = os.path.join(vis, 'FIELD')
    field_names = [str(x) for x in _getcol(fld, 'NAME')]
    field_source_ids = [int(x) for x in _getcol(fld, 'SOURCE_ID')]
    meta['nfield'] = len(field_names)
    meta['fields'] = [
        {'field_id': i, 'name': field_names[i], 'source_id': field_source_ids[i]}
        for i in range(len(field_names))
    ]

    src = os.path.join(vis, 'SOURCE')
    src_ids = [int(x) for x in _getcol(src, 'SOURCE_ID')]
    src_names = [str(x) for x in _getcol(src, 'NAME')]
    source_name = {}
    for sid, name in zip(src_ids, src_names):
        source_name.setdefault(sid, name)
    meta['nsource'] = len(source_name)
    meta['sources'] = [
        {'source_id': sid, 'name': source_name[sid]}
        for sid in sorted(source_name)
    ]

    # --- spectral windows ----------------------------------------------
    spw_tab = os.path.join(vis, 'SPECTRAL_WINDOW')
    nspw = _open_tb(spw_tab)
    if isinstance(nspw, bool):
        nspw = tb.nrows()
        tb.close()
    else:
        nspw = nspw.nrows()
        nspw.close()
    ref_freq = [_first_scalar(x) for x in _getcol_rows(spw_tab, 'REF_FREQUENCY')]
    num_chan = [int(x) for x in _getcol(spw_tab, 'NUM_CHAN')]
    chan_width = [_first_scalar(x) for x in _getcol_rows(spw_tab, 'CHAN_WIDTH')]
    total_bw = [float(x) for x in _getcol(spw_tab, 'TOTAL_BANDWIDTH')]
    try:
        sideband = [int(x) for x in _getcol(spw_tab, 'NET_SIDEBAND')]
    except Exception:
        sideband = [None] * nspw
    try:
        spw_names = [str(x) for x in _getcol(spw_tab, 'NAME')]
    except Exception:
        spw_names = [''] * nspw
    chan_freq = _getcol_rows(spw_tab, 'CHAN_FREQ')

    dd_tab = os.path.join(vis, 'DATA_DESCRIPTION')
    dd_spw = [int(x) for x in _getcol(dd_tab, 'SPECTRAL_WINDOW_ID')]
    dd_pol = [int(x) for x in _getcol(dd_tab, 'POLARIZATION_ID')]
    used_spw_ids = sorted(set(dd_spw))
    meta['ndata_description'] = len(dd_spw)
    meta['data_descriptions'] = [
        {'data_description_id': i, 'spw_id': dd_spw[i], 'pol_id': dd_pol[i]}
        for i in range(len(dd_spw))
    ]
    dd_by_id = {i: dd_spw[i] for i in range(len(dd_spw))}

    meta['nspw'] = nspw
    meta['used_spw_ids'] = used_spw_ids
    meta['spws'] = []
    for i in range(nspw):
        cf = np.ravel(chan_freq[i]).astype(float)
        meta['spws'].append({
            'spw_id': i,
            'name': spw_names[i],
            'ref_frequency': float(ref_freq[i]),
            'num_chan': num_chan[i],
            'chan_width': float(chan_width[i]),
            'total_bandwidth': float(total_bw[i]),
            'net_sideband': sideband[i],
            'freq_min': float(np.min(cf)) if cf.size else None,
            'freq_max': float(np.max(cf)) if cf.size else None,
            'in_data': i in used_spw_ids,
        })

    # --- polarization ----------------------------------------------------
    pol_tab = os.path.join(vis, 'POLARIZATION')
    try:
        pol_num_corr = [int(x) for x in _getcol(pol_tab, 'NUM_CORR')]
    except Exception:
        pol_num_corr = []
    meta['npol'] = len(pol_num_corr)
    meta['pol_ids'] = list(range(len(pol_num_corr)))
    meta['pol_num_corr'] = pol_num_corr

    # --- state -----------------------------------------------------------
    state_tab = os.path.join(vis, 'STATE')
    state_modes = [str(x) for x in _getcol(state_tab, 'OBS_MODE')]

    # --- main table --------------------------------------------------------
    # Read the index columns in one pass and aggregate per scan.  The
    # main table of a raw ALMA MS is large, so only the four columns
    # needed for the scan inventory are loaded.
    _open_tb(vis)
    try:
        scan_arr = tb.getcol('SCAN_NUMBER')
        field_arr = tb.getcol('FIELD_ID')
        dd_arr = tb.getcol('DATA_DESC_ID')
        state_arr = tb.getcol('STATE_ID')
        time_arr = tb.getcol('TIME')
    finally:
        tb.close()
    meta['nrows'] = int(len(scan_arr))

    per_scan = {}
    for scan, fid, dd, sid, t in zip(scan_arr, field_arr, dd_arr, state_arr, time_arr):
        scan = int(scan)
        entry = per_scan.setdefault(scan, {
            'scan': scan, 'field_ids': set(), 'spw_ids': set(),
            'obs_modes': set(), 'nrows': 0,
            'start_time': float(t), 'end_time': float(t),
        })
        entry['field_ids'].add(int(fid))
        entry['spw_ids'].add(dd_by_id.get(int(dd), int(dd)))
        entry['obs_modes'].add(state_modes[int(sid)])
        entry['nrows'] += 1
        if float(t) < entry['start_time']:
            entry['start_time'] = float(t)
        if float(t) > entry['end_time']:
            entry['end_time'] = float(t)

    scans = []
    for scan in sorted(per_scan):
        e = per_scan[scan]
        field_ids = sorted(e['field_ids'])
        source_ids = sorted(set(field_source_ids[f] for f in field_ids
                                if f < len(field_source_ids)))
        roles = []
        for mode in sorted(e['obs_modes']):
            role = _obs_mode_role(mode)
            if role not in roles:
                roles.append(role)
        scans.append({
            'scan': scan,
            'field_ids': field_ids,
            'field_names': [field_names[f] for f in field_ids
                            if f < len(field_names)],
            'source_ids': source_ids,
            'source_names': [source_name.get(s, '') for s in source_ids],
            'spw_ids': sorted(e['spw_ids']),
            'obs_modes': sorted(e['obs_modes']),
            'roles': roles,
            'nrows': e['nrows'],
            'start_time': e['start_time'],
            'end_time': e['end_time'],
        })
    meta['nscan'] = len(scans)
    meta['scans'] = scans

    # --- calibrators -------------------------------------------------------
    calibrators = {role: {} for role in
                   ('bandpass', 'ampli', 'phase', 'target', 'other')}
    for sc in scans:
        for role in sc['roles']:
            for sid in sc['source_ids']:
                c = calibrators[role].setdefault(sid, {
                    'source_id': sid, 'name': source_name.get(sid, ''),
                    'field_ids': set(), 'scans': [],
                })
                c['field_ids'].update(sc['field_ids'])
                c['scans'].append(sc['scan'])
    meta['calibrators'] = {}
    for role, by_sid in calibrators.items():
        meta['calibrators'][role] = [
            {'source_id': sid,
             'name': by_sid[sid]['name'],
             'field_ids': sorted(by_sid[sid]['field_ids']),
             'scans': sorted(by_sid[sid]['scans'])}
            for sid in sorted(by_sid)
        ]

    if verbose:
        _print_meta(meta)
    return meta


def _print_meta(meta):
    """Human-readable summary of the dict returned by get_ms_meta."""
    print('=== MS meta: %s ===' % meta['vis'])
    print('project: %s  telescope: %s  rows: %d' % (
        meta.get('project'), meta.get('telescope'), meta['nrows']))
    print('antennas: %d (%s)' % (meta['nantenna'], ', '.join(meta['antenna_names'])))
    print('fields: %d' % meta['nfield'])
    for f in meta['fields']:
        print('  field %2d: %-30s source_id=%d' % (f['field_id'], f['name'], f['source_id']))
    print('sources: %d' % meta['nsource'])
    for s in meta['sources']:
        print('  source %d: %s' % (s['source_id'], s['name']))
    print('spectral windows: %d in table, %d in data (%s)' % (
        meta['nspw'], len(meta['used_spw_ids']), ', '.join(str(i) for i in meta['used_spw_ids'])))
    for spw in meta['spws']:
        if spw['in_data']:
            print('  spw %2d: ref=%.4f GHz nchan=%d bw=%.4f GHz chans %.4f-%.4f GHz' % (
                spw['spw_id'], spw['ref_frequency'] / 1e9, spw['num_chan'],
                spw['total_bandwidth'] / 1e9, spw['freq_min'] / 1e9, spw['freq_max'] / 1e9))
    print('data descriptions: %d  polarizations: %d (num_corr=%s)' % (
        meta['ndata_description'], meta['npol'], meta['pol_num_corr']))
    print('scans: %d' % meta['nscan'])
    for sc in meta['scans']:
        print('  scan %2d: %s  source=%s  spw=%s  roles=%s' % (
            sc['scan'], ','.join(sc['field_names']), ','.join(sc['source_names']),
            ','.join(str(i) for i in sc['spw_ids']), ','.join(sc['roles'])))
    for role in ('bandpass', 'ampli', 'phase', 'target', 'other'):
        cals = meta['calibrators'][role]
        if cals:
            print('%s calibrators: %s' % (role, '; '.join(
                '%s (field %s, scans %s)' % (c['name'],
                    ','.join(str(i) for i in c['field_ids']),
                    ','.join(str(i) for i in c['scans']))
                for c in cals)))
