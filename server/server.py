#! /usr/bin/env python

import errno
import os
import uuid
import re
import json
from subprocess import call
from flask import Flask, send_from_directory, request, jsonify
from flask_cors import CORS
from werkzeug.utils import secure_filename

SAGEWS = os.path.dirname(os.path.abspath(__file__))

app = Flask(__name__)
CORS(app)
app.config['SAGE'] = os.path.join(SAGEWS, "..")
app.config['UPLOAD_FOLDER'] = os.path.join(app.config['SAGE'], "data")
app.config['MAX_CONTENT_LENGTH'] = 8 * 1024 * 1024   #maximum of 8MB

GENOME_VALUE_RE = re.compile(r'^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$')
TRIM_MIN = 0
TRIM_MAX = 1000

def valid_trim(value):
    return re.fullmatch(r'[0-9]{1,4}', value) is not None and TRIM_MIN <= int(value) <= TRIM_MAX

def known_genome(genome):
    # Only the genomes offered in the genome index are valid references
    if GENOME_VALUE_RE.fullmatch(genome) is None:
        return False
    with open(os.path.join(app.config['SAGE'], "fm", "genomeindexindex.json"), "r") as idx:
        return genome in [entry.get("file") for entry in json.load(idx)]

def allowed_file(filename):
    return '.' in filename and filename.rsplit('.', 1)[1].lower() in set(['scf','abi','ab1','ab!','ab', 'json', 'fasta', 'fas', 'fa'])

@app.route('/api/v1/upload', methods=['POST'])
def upload_file():
    uuidstr = str(uuid.uuid4())

    # Get subfolder
    sf = os.path.join(app.config['UPLOAD_FOLDER'], uuidstr[0:2])
    if not os.path.exists(sf):
        os.makedirs(sf)

    # Experiment
    if 'leftTrim' not in request.form.keys():
        return jsonify(errors=[{"title": "leftTrim parameter name is missing!"}]), 400
    if 'rightTrim' not in request.form.keys():
        return jsonify(errors=[{"title": "rightTrim parameter name is missing!"}]), 400
    lTrim = request.form['leftTrim']
    rTrim = request.form['rightTrim']
    if not valid_trim(lTrim) or not valid_trim(rTrim):
        return jsonify(errors=[{"title": "Trim sizes must be integers between " + str(TRIM_MIN) + " and " + str(TRIM_MAX) + "!"}]), 400
    lTrim = str(int(lTrim))
    rTrim = str(int(rTrim))

    if 'showExample' in request.form.keys():
        fexpname = os.path.join(SAGEWS, "sample.abi")
        genome = os.path.join(SAGEWS, "sample.fa")
    else:
        if 'queryFile' not in request.files:
            return jsonify(errors = [{"title": "Chromatogram file is missing!"}]), 400
        fexp = request.files['queryFile']
        if fexp.filename == '':
            return jsonify(errors = [{"title": "Chromatogram file name is missing!"}]), 400
        if not allowed_file(fexp.filename):
            return jsonify(errors = [{"title": "Chromatogram file has incorrect file type!"}]), 400
        fexpname = os.path.join(sf, "sage_" + uuidstr + "_query_" + secure_filename(fexp.filename))
        fexp.save(fexpname)

        # Genome
        if 'genome' in request.form.keys():
            genome = request.form['genome']
            if genome == '':
                return jsonify(errors = [{"title": "Genome index is missing!"}]), 400
            if not known_genome(genome):
                return jsonify(errors = [{"title": "Unknown genome index!"}]), 400
            genome = os.path.join(app.config['SAGE'], "fm", genome)
            if not os.path.isfile(genome):
                return jsonify(errors = [{"title": "Genome index file is missing!"}]), 400
        elif 'fastaFile' in request.files.keys():
            fafile = request.files['fastaFile']
            if fafile.filename == '':
                return jsonify(errors = [{"title": "Fasta file is missing!"}]), 400
            if not allowed_file(fafile.filename):
                return jsonify(errors = [{"title": "Fasta file has incorrect file type!"}]), 400
            genome = os.path.join(sf, "sage_" + uuidstr + "_ref_" + secure_filename(fafile.filename))
            fafile.save(genome)
        elif 'chromatogramFile' in request.files.keys():
            wtabfile = request.files['chromatogramFile']
            if wtabfile.filename == '':
                return jsonify(errors = [{"title": "Wildtype Chromatogram file is missing!"}]), 400
            if not allowed_file(wtabfile.filename):
                return jsonify(errors = [{"title": "Wildtype Chromatogram file has incorrect file type!"}]), 400
            genome = os.path.join(sf, "sage_" + uuidstr + "_ref_" + secure_filename(wtabfile.filename))
            wtabfile.save(genome)
        else:
            return jsonify(errors = [{"title": "No input reference file provided!"}]), 400

    # Run sage
    outfile = os.path.join(sf, "sage_" + uuidstr)
    logfile = os.path.join(sf, "sage_" + uuidstr + ".log")
    errfile = os.path.join(sf, "sage_" + uuidstr + ".err")
    with open(logfile, "w") as log:
        with open(errfile, "w") as err:
            try:
                return_code = call(['tracy', 'align',
                                    '--trimLeft', lTrim,
                                    '--trimRight', rTrim,
                                    '-r', genome,
                                    '-o', outfile,
                                    fexpname], stdout=log, stderr=err)
            except OSError as e:
                if e.errno == errno.ENOENT:
                    return jsonify(errors = [{"title": "Binary ./tracy not found!"}]), 400
                else:
                    return jsonify(errors = [{"title": "OSError " + str(e.errno)  + " running binary ./tracy!"}]), 400
    if return_code != 0:
        errInfo = "!"
        with open(errfile, "r") as err:
            errInfo = ": " + err.read()
        return jsonify(errors = [{"title": "Error in running sage" + errInfo}]), 400
    return jsonify(data = json.loads(open(outfile + ".json").read()))

@app.route('/api/v1/genomeindex', methods=['POST'])
def genomeind():
    return send_from_directory(os.path.join(SAGEWS, "../fm"),"genomeindexindex.json"), 200

@app.route('/api/v1/health', methods=['GET'])
def health():
    return jsonify(status="OK")

if __name__ == '__main__':
    app.run(host = '0.0.0.0', port=3300, debug = True, threaded=True)
