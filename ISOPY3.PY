# -*- coding: utf-8 -*-
"""
I want this to be a fully functional ISOPY package. This builds off the work of
Ben Frandsen, and his work builds off of others.

Current packages in Testing:
    ISODISTORT
    ISOCIF
    ISOSUBGROUP (New in version 3)
    Runbatch

A program to communicate directly with the ISOCIF, ISODISTORT, and ISOSUBGROUP
packages on the ISOTROPY server.

This work builds off of the isopy package developed by Dr. Frandsen at BYU.
His work was built off of the work of others; see the isopy package for details.
I need to add in "detect higher symmetry" feature for this program.
I would also like to add in the option to drop the symmetry to P1

WIP - Work In Progress. Use at your own risk!

To-Do:
    Add in magnetism
    Add in basis selection test (i.e. find the best basis, lowest RSS)
    Improve basis selection

Current Projects (not yet ready for testing):
    Automatic improvement of the lattice parameters (ISOCIF)
    Methods 1 and 2 in ISODISTORT

"""

import requests
import re
import os
import time
import itertools
import numpy as np
import csv
import threading
from fractions import Fraction
from pathlib import Path

class IsoPyError(Exception):
    """Base class for exceptions in this module."""
    pass

class ConnectionError(IsoPyError):
    """Raised when the ISOTROPY server cannot be reached."""
    pass

class IsoOptionError(IsoPyError):
    """Raised when an invalid ISOCIF/ISODISTORT/ISOSUBGROUP option is provided."""
    pass


class Isopy:

    ### Function for ISOCIF and ISODISTORT    
    def __init__(self, errorsQ = True, verbose = False):
        self.site_Dict = {'ISOCIF':["https://iso.byu.edu/isocifuploadfile.php",
                                    "https://iso.byu.edu/isocifform.php"],
                          'ISODISTORT':["https://iso.byu.edu/isodistortuploadfile.php",
                                        "https://iso.byu.edu/isodistortform.php"],
                          'ISOSUBGROUP':["https://iso.byu.edu/isosubgroup.php",
                                         "https://iso.byu.edu/isosubgroupform.php"]}
        self.coords = ["0","0","0"] #Old, deprecated
        self.distort_opts = ['isovizdistortion', #Available ISODISTORT opts
                      'isovizdiffraction',
                      'structurefile',
                      'distortionfile',
                      'domains',
                      'primary',
                      'modesdetails',
                      'completemodesdetails',
                      'topas',
                      'fullprof',
                      'irreps',
                      'tree']

        self.isocif_opts = [b"viewparent", #Available ISOCIF opts
                            b"adjust",
                            b"changesetting",
                            b"changelattice",
                            b"findsym",
                            b"p1reduction",
                            b"savecif"]

        #### Recommended by Gemini
        self.session = requests.Session()
        self.error_tracker = '' #track specific errors accumulated in Batch mode
        self.error_fpath = os.getcwd() # not sure this is needed
        self.raise_errors = errorsQ # set this to False to turn of errors (WIP)
        self.badFileList = []
        self.badFileQ = False #determine which files are bad
        self.current_file = "" #not necessary?
        self.verbose = verbose #set overall verbosity
        self.clean = False # whether to clean ISOCIF files (WIP)
        self.basis_rec = [] #List of recommended bases from ISODISTORT
        self.isocif_warnings = [] # ISOCIF disorder/occupancy warnings for current CIF
        self.isocif_messages = [] # raw text snippets mentioning disorder/occupancy
        self.isocif_rejection_reasons = [] # warnings indicating disorder/overlapping sites
        self._request_lock = threading.Lock()
        self._request_semaphore = threading.BoundedSemaphore(10)
        self._request_times = []
        
        # Rate limit all session posts and gets (max 10 requests per 10 seconds)
        original_post = self.session.post
        def rate_limited_post(*args, **kwargs):
            with self._request_semaphore:
                self._rate_limit()
                return original_post(*args, **kwargs)
        self.session.post = rate_limited_post

        original_get = self.session.get
        def rate_limited_get(*args, **kwargs):
            with self._request_semaphore:
                self._rate_limit()
                return original_get(*args, **kwargs)
        self.session.get = rate_limited_get
        pass


    def _rate_limit(self):
        """Ensures at most 10 requests are made to the server in any 10-second window."""
        with self._request_lock:
            now = time.time()
            self._request_times = [t for t in self._request_times if now - t < 10.0]
            if len(self._request_times) >= 10:
                sleep_time = 10.0 - (now - self._request_times[0])
                if sleep_time > 0:
                    if self.verbose:
                        print(f"Rate limit: sleeping for {sleep_time:.2f} seconds to protect server...")
                    time.sleep(sleep_time)
                now = time.time()
                self._request_times = [t for t in self._request_times if now - t < 10.0]
            self._request_times.append(time.time())


    @staticmethod
    def _check_http_response(response, context):
        """Raise instead of treating an HTTP error page as an ISOTROPY result."""
        status = getattr(response, "status_code", None)
        body = getattr(response, "content", b"") or b""
        text = body[:2000].decode("utf-8", errors="replace")
        lowered = text.lower()
        if status != 200:
            raise ConnectionError(
                f"{context} returned HTTP {status}: {text[:500].strip()}")
        if ("forbidden" in lowered or "too many requests" in lowered
                or "access denied" in lowered or "service unavailable" in lowered
                or "temporarily unavailable" in lowered):
            raise ConnectionError(
                f"{context} returned an error page instead of an ISOTROPY result: "
                f"{text[:500].strip()}")


    @staticmethod
    def _cif_tokens(text):
        """Tokenize the ordinary CIF values needed to inspect atom-site loops."""
        token_re = re.compile(r"'(?:[^']*)'|\"(?:[^\"]*)\"|#[^\n]*|[^\s#]+")
        tokens = []
        in_text_field = False
        for line in text.splitlines():
            if line.startswith(";"):
                in_text_field = not in_text_field
                continue
            if in_text_field:
                continue
            for match in token_re.finditer(line):
                token = match.group(0)
                if token.startswith("#"):
                    break
                if len(token) >= 2 and token[0] == token[-1] and token[0] in "'\"":
                    token = token[1:-1]
                tokens.append(token)
        return tokens


    @staticmethod
    def _cif_number(value):
        """Read a CIF number, including an optional parenthesized uncertainty."""
        match = re.match(
            r"^([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?)(?:\(\d+\))?$",
            value)
        return float(match.group(1)) if match else None


    @classmethod
    def _inspect_cif_sites(cls, content):
        """Return atom-site occupancy conflicts, or a parsing error if not CIF."""
        if isinstance(content, bytes):
            text = content.decode("utf-8", errors="replace")
        else:
            text = str(content)
        if re.search(r"<!doctype\s+html|<html\b", text[:2000], re.IGNORECASE):
            raise ConnectionError("ISOCIF returned HTML instead of a CIF file.")

        tokens = cls._cif_tokens(text)
        atom_sites = []
        i = 0
        while i < len(tokens):
            if tokens[i].lower() != "loop_":
                i += 1
                continue
            i += 1
            tags = []
            while i < len(tokens) and tokens[i].startswith("_"):
                tags.append(tokens[i].lower())
                i += 1
            if "_atom_site_label" not in tags:
                while i < len(tokens) and tokens[i].lower() != "loop_" and not tokens[i].startswith("_") and not tokens[i].lower().startswith(("data_", "save_")):
                    i += 1
                continue

            values = []
            while i < len(tokens):
                token = tokens[i]
                if (token.lower() == "loop_" or token.startswith("_")
                        or token.lower().startswith(("data_", "save_"))):
                    break
                values.append(token)
                i += 1
            if not tags or len(values) % len(tags):
                raise ConnectionError("Malformed atom-site loop in ISOCIF CIF response.")

            index = {tag: n for n, tag in enumerate(tags)}
            required = ("_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z")
            if any(tag not in index for tag in required):
                raise ConnectionError("CIF atom-site loop is missing fractional coordinates.")
            occupancy_index = index.get("_atom_site_occupancy")
            label_index = index["_atom_site_label"]
            for start in range(0, len(values), len(tags)):
                row = values[start:start + len(tags)]
                label = row[label_index]
                coords = [cls._cif_number(row[index[tag]]) for tag in required]
                if any(coord is None for coord in coords):
                    raise ConnectionError(f"CIF has invalid fractional coordinates for site {label}.")
                occupancy = (1.0 if occupancy_index is None
                             else cls._cif_number(row[occupancy_index]))
                if occupancy is None:
                    raise ConnectionError(f"CIF has unknown or invalid occupancy for site {label}.")
                wrapped = tuple(round(value % 1.0, 5) % 1.0 for value in coords)
                atom_sites.append((label, wrapped, occupancy))

        if not atom_sites:
            raise ConnectionError("ISOCIF response has no parseable CIF atom-site loop.")

        reasons = []
        for label, _, occupancy in atom_sites:
            if occupancy < 0.99999:
                reasons.append(f"Site {label} has partial occupancy ({occupancy:g}).")
            elif occupancy > 1.00001:
                reasons.append(f"Site {label} has occupancy greater than 1 ({occupancy:g}).")

        coincident = {}
        for label, coords, occupancy in atom_sites:
            coincident.setdefault(coords, []).append((label, occupancy))
        for sites in coincident.values():
            total = sum(occupancy for _, occupancy in sites)
            if len(sites) > 1 and total > 1.00001:
                labels = ", ".join(label for label, _ in sites)
                reasons.append(
                    f"Coincident atom sites {labels} have combined occupancy {total:g}.")
        return reasons


    def _upload_cif(self, cif, uploadurl, verbose = False) -> str:
        """
        Upload a CIF file.

        Args:
            cif_path (str): Path to the CIF file.
            verbose (bool): Allow print statements in code
            uploadurl (str): URL location for file upload

        Returns:
            str: The filename returned by ISODISTORT.

        Raises:
            urlError: No URL was provided
            ConnectionError: The server was unable to handle the request
        """

        with open(cif, 'rb') as f:
            up = {'toProcess': (os.path.basename(cif), f)}
            posted = self.session.post(uploadurl, files=up)
        self._check_http_response(posted, "ISOCIF upload")

        if verbose:
            print('Attempting to establish contact with ISOTROPY server')
        if verbose:
            print('Contact Established. Proceeding to upload file')

        out = posted.text #Grab the html as a text response from the server
        match = re.search(r'VALUE\s*=\s*["\']([^"\']+)["\']', out, re.IGNORECASE)
        if not match:
            raise ConnectionError(
                "ISOCIF upload response did not contain the expected file token; "
                "the server response was not a valid upload form.")
        fname = match.group(1)

        return fname


    #### I may be able to put this inside the upload CIF function
    def _parent_cif(self, fname,  upload_site, verbose = False):
        #posts initially uploaded CIF, sets all data
        up = {'filename': fname, 'input': 'uploadparentcif'}
        out = self.session.post(upload_site, up)

        line_iter = out.iter_lines() #grab the server response

        #collect all hidden variables, breaker not necessary
        data = self._grab_data(line_iter, "ZZZZ")
        return out, data


    def _grab_data(self, line_iter, breaker, wyckoffnum = b"") -> dict:
        """
        Parameters
        ----------
        line_iter : Generator
            DESCRIPTION.
        breaker : bit-string
            DESCRIPTION.
        wyckoffnum : bit-string, optional
            DESCRIPTION. The default is b"".

        Raises
        ------
        ValueError
            DESCRIPTION.

        Returns
        -------
        dict
            DESCRIPTION.

        """
        options = False
        data = {} #create a blank dictionary that we will populate in the for loop
        #This is used to get the right ISOCIF option
        if type(breaker) == type("str"): #make sure that the breaker is the right form of string
            breaker = breaker.encode("utf")

        optionCounter = False # Whether to count the number of recommended number of distortion bases
        for line in line_iter:
            if breaker in line and b'page' not in line:
                break

            # Retain ISOCIF's server-side disorder and occupancy messages.
            # They are advisory: detection does not itself resolve disorder.
            decoded = line.decode('utf-8', errors='replace')
            plain = re.sub(r'<[^>]+>', ' ', decoded)
            plain = re.sub(r'\s+', ' ', plain).strip()
            # ISOCIF's potential-disorder signal can be phrased as a generic
            # warning (for example, that same-type atoms are too near), not
            # necessarily with the word "disorder" in the message.
            if plain and re.search(
                    r'warning|disorder|partial occupan|occupancy|too near|overlap',
                    plain, flags=re.IGNORECASE):
                if plain not in self.isocif_messages:
                    self.isocif_messages.append(plain)
                if re.search(r'warn|potential|possible|disorder|too near|overlap',
                             plain, flags=re.IGNORECASE):
                    if plain not in self.isocif_warnings:
                        self.isocif_warnings.append(plain)

            #error code line
            if b"exit" in line or b"Error" in line or b"Try" in line:
                self.badFileQ = True

                if self.raise_errors:
                    raise ValueError(line)

                else:
                    self.badFileList.append(self.current_file)
                    self.error_tracker = line.decode('utf-8')


            if b'"text"' in line.lower(): #grab open variables and pass them onto the next step
                text = line.decode('utf-8')
                keys = re.findall('(?i)name="(.+?)" [scv]', text)
                values = re.findall('(?i)value=(.+?)[>c]', text)
                data = data | dict(zip(keys,values))

            if b'INPUT TYPE="hidden"' in line: #grab hidden variables and pass them onto the next step
                items = line.decode('utf-8').split(' ', 3)
                name = items[2].split('=')[1].strip('"') 
                val = items[3].split('=', 1)[1].strip('>"')
                data[name] = val
            
            
            ### Specify is for specifying a basis
            if b'basisselect' in line:
                optionCounter = 0 #How many options do I have?
                options = True #find the start of the options
                
            if options and b'OPTION VALUE' in line:
                optionCounter += 1
                data['inputbasis'] = 'list'
                items = line.decode('utf-8')
                
                if '"' in items and '>' in items:
                    data['basisselect'] = items[items.index('"')+1:items.index('>')-1]
                    basis_option = [items[items.index('"')+1:items.index('>')-1]]
                    if basis_option not in self.basis_rec:
                        self.basis_rec.append([items[items.index('"')+1:items.index('>')-1]])
                    
                else:
                    continue

            
            if b'Specify basis'  in line:
                options = False
                
            
            if b'RADIO' in line and b'CHECKED' in line: # For selecting bubble option
                items = line.decode('utf-8').split(' ', 3)
                name = items[2].split('"')[1]
                val = items[3].split('"')[1]
                data[name] = val
                
            ### This routine looks to see if there is a recommended basis
            if b"adjust" in line:
                if self.verbose:
                    print("ISOCIF has detected a better basis for this space group.")
                # print("Automatically switching to this basis...")
                # write out this code...
            
        return data

    @staticmethod
    def _is_disorder_warning(message):
        """Whether an ISOCIF warning indicates disorder or conflicting sites.

        Deliberately conservative: this project keeps only structures for
        which ISOCIF did not report partial occupancy, overlapping sites,
        over-occupancy, or suspiciously close same-species atoms.
        """
        return bool(re.search(
            r'disorder|partial occupan|occupancy.{0,40}(?:greater|exceed|over|less|below)'
            r'|(?:greater|exceed|over).{0,40}occupancy'
            r'|same position|overlap|too near|too close',
            message, flags=re.IGNORECASE))


    ### Functions for ISOCIF
    def _post_isocif(self, fname, option = b"savecif", up = {},zero = False,
                    atom = ""):
        """
        fname : str
            Name of the file in the ISOTRPY suite. Should end in ".iso"
        option : bstr, optional
            Select an option avaiable in the ISOCIF program. Options include:
                [b"viewparent", b"adjust", b"changesetting", b"changelattice",
                 b"findsym", b"p1reduction", b"savecif"]
            The default is b"savecif".
        up : dict, optional
            Send specific data to the ISOCIF program. The default is {}.
        zero : Bool, optional
            Shift the origin of the output to a particular location. Work in
            progress. The default is False.

        Raises
        ------
        Exception
            optionError:
                The option selected is not an available option in ISOCIF
        Exception
            isoError:
                The uploaded file/data was unreadable by ISOCIF


        Returns
        -------
        out : TYPE
            DESCRIPTION.
        data : dict
            DESCRIPTION.

        """
        if self.verbose:
            print(f"\tpost_isocif subroutine on:\t{fname.split('/')[-1]}")

        if option not in self.isocif_opts:
            raise Exception("optionError: Invalid option selected. "+\
                            "Please select an option "+\
                            f"from this list: \n {self.isocif_opts}")

        #posts initially uploaded CIF, sets all data
        if not up: #populate up if it is empty
            up = {'filename': fname, 'input': 'uploadcif'}
            out = self.session.post(self.site_Dict["ISOCIF"][-1], up)
            self._check_http_response(out, "ISOCIF form request")
            line_iter = out.iter_lines()
        else:
            out = self.session.post(self.site_Dict["ISOCIF"][-1], up)
            self._check_http_response(out, "ISOCIF form request")
            line_iter = out.iter_lines()

        data = {}

        #
        breaker  = b"ZZZ"
        if option != b"savecif": #break when you have hit the option you want!
            breaker = self.isocif_opts[(self.isocif_opts.index(option)+1)]
    
        # Not sure what this is for, and if it is needed  
        if atom: # I think this can be deprecated (shifting unit cell)
            line = str([s for s in out.content.decode("utf-8").split("\n") if
                atom in s and 'wyatomtype' in s])
            wyckoffnum = (line.split(b"mtype"))[-1].split(b'"')[0]
        else:
            wyckoffnum = b"ZZZZ"

        data = data | self._grab_data(line_iter, breaker,
                                     wyckoffnum = wyckoffnum)
        return out, data


    def _post_process(self, data, ISO_FORM_SITE, outfilename):
        """
        Parameters
        ----------
        data : dict
            dictionary with all of the data to generate a final CIF output.
        outfilename : str
            name (and possibly location) of the output file


        """
        out = self.session.post(ISO_FORM_SITE, data=data)

        if "isocif" in ISO_FORM_SITE: # this is for ISOCIF
            self._check_http_response(out, "ISOCIF save request")
            site_issues = self._inspect_cif_sites(out.content)
            if site_issues:
                return {"status": "discarded", "reasons": site_issues}
            with open(outfilename, "wb") as f:
                f.write(out.content)
            return {"status": "cleaned", "output": outfilename}
            
        else: # This is for ISODISTORT
            txtlst = [lin for lin in re.split(rb'\n|</b>|<b>',out.content.strip(b"</b>"))[43:-7] if lin != b'']
            
            if len(txtlst) > 0:
                f = open(outfilename,"wb")
                f.write(b"\n".join(txtlst))
                f.close()
        
        return

    def ISOCIF(self, fpath, foutpath, options = [b'savecif'], verbose = False):
        """
        Full master function for using ISOCIF (single files). For multiple
        files, use the run_batch feature.

        Parameters
        ----------
        fpath : str
            Full file path of the file (including the file name).
        foutpath : TYPE
            DESCRIPTION.
        options : TYPE, optional
            DESCRIPTION. The default is b'savecif'.
        verbose : TYPE, optional
            DESCRIPTION. The default is False.

        Raises
        ------
        Exception
            DESCRIPTION.

        Returns
        -------
        dict
            A result with status ``cleaned``, ``discarded``, or ``error``.

        """
        self.isocif_warnings = []
        self.isocif_messages = []
        self.isocif_rejection_reasons = []
        self.current_file = fpath
        self.badFileQ = False

        # Warn the user if their file will be overwritten
        if fpath == foutpath:
            print("Warning!!\nThis will overwrite your input file!")
            override = input("Would you like to proceed? y/n/help ")
            while override not in ["y","n","help"]:
                override = input("Would you like to proceed? y/n/help ")

            if override == "help":
                print("""You have declared your upload file path to be
                identical to your download file path, which will cause your
                original upload file to be overwritten. If you would like to
                avoid this, press 'n', and change the download file path""" )
                override = input("Would you like to proceed? y/n/help ")

            if override == "n":
                return
            elif override == "y":
                pass

        if not set(options).issubset(self.isocif_opts):
            raise ValueError("Invalid option(s) selected. Please select a "+\
                             "valid option. See self.isocif_opts for a list "+\
                             "of valid options")

        encoded_issues = []

        def fail(status, message, warnings=(), error=""):
            self.badFileQ = True
            if fpath not in self.badFileList:
                self.badFileList.append(fpath)
            self.error_tracker = message
            return {"status": status, "input": fpath,
                    "output": None, "warnings": tuple(warnings),
                    "encoded_issues": tuple(encoded_issues),
                    "error": error or (message if status == "error" else "")}

        # Screen the input structure locally as well as using ISOCIF. This
        # catches fully occupied rows at identical coordinates even if the
        # server later returns an access-denied page instead of a result.
        try:
            encoded_issues = self._inspect_cif_sites(Path(fpath).read_bytes())
        except (OSError, ConnectionError) as exc:
            return fail("error", f"Could not validate input CIF: {exc}")

        try:
            step = self._upload_cif(fpath, self.site_Dict['ISOCIF'][0])
            data = {}
            for j in options:
                _, data = self._post_isocif(step, option=j, up=data)

            self.isocif_rejection_reasons = [
                warning for warning in self.isocif_warnings
                if self._is_disorder_warning(warning)
            ]
            combined_issues = encoded_issues + self.isocif_rejection_reasons
            if combined_issues:
                reasons = []
                if encoded_issues:
                    reasons.append("Encoded atom-site check: " + "; ".join(encoded_issues))
                if self.isocif_rejection_reasons:
                    reasons.append("ISOCIF warnings: " + "; ".join(
                        self.isocif_rejection_reasons))
                self.error_tracker = " | ".join(reasons)
                if verbose or self.verbose:
                    print(f"Discarding {fpath}: encoded and ISOCIF checks completed.")
                    for warning in encoded_issues:
                        print("  Encoded check: " + warning)
                    for warning in self.isocif_rejection_reasons:
                        print("  ISOCIF: " + warning)
                return fail("discarded", self.error_tracker,
                            self.isocif_rejection_reasons)

            saved = self._post_process(data, self.site_Dict['ISOCIF'][1], foutpath)
            if saved and saved.get("status") == "discarded":
                output_issues = saved.get("reasons", [])
                self.error_tracker = "Output atom-site check: " + "; ".join(output_issues)
                return fail("discarded", self.error_tracker,
                            self.isocif_rejection_reasons,
                            error="; ".join(output_issues))
        except (ConnectionError, requests.RequestException, OSError) as exc:
            message = str(exc)
            if verbose or self.verbose:
                print(f"ISOCIF failed for {fpath}: {message}")
            if encoded_issues:
                return fail(
                    "discarded", "Encoded atom-site check found disorder; ISOCIF "
                    "check failed before corroboration.", error=message)
            return fail("error", message)

        if self.isocif_warnings and (verbose or self.verbose):
            print("ISOCIF disorder/occupancy warning(s):")
            for warning in self.isocif_warnings:
                print("  " + warning)

        if self.verbose:
            print("Pause enabled")
        time.sleep(3)

        return {"status": "cleaned", "input": fpath, "output": foutpath,
                "warnings": tuple(self.isocif_warnings),
                "encoded_issues": tuple(encoded_issues), "error": ""}

    ### Functions for ISODISTORT
    def _set_data_m3(self, out, data, var_dict = {}, selection = 1): #WIP Maybe generator (x2)
        """

        Parameters
        ----------
        out : Return object
            The server response to the post request
        data : dict
            All the data to upload and pass to ISODISTORT
        var_dict : dict, optional
            Method for selecting additional options on the ISODISTORT server. 
            The default is {}.
        selection : int, optional
            DESCRIPTION. The default is 1.

        Returns
        -------
        out : Response object
            DESCRIPTION.
        data : dict
            The data extracted from ISODISTORT after the last process.

        """
        ISO_FORM_SITE = "https://iso.byu.edu/iso/isodistortform.php"
        
        line_iter = out.iter_lines()


        for line in line_iter:
            data = data | self.grabData(line, b'Method 4')

        
        ### These 1st two options are setting the child subgroup to P1
        ### This needs to be changed in the future
        data['subgroupsym'] = '1 P1 C1-1'
        data['pointgroupsym'] = '0'
        data['latticetype'] = 'direct'
        data['centering'] = 'd' #d for default
        # data['basis11'] = '1' This and others 

        data = data | var_dict
        #For later: allow non-default selections of types of distortions 
        #to be considered. Examples shown below.
        #del data['includedisplacive001'] #de-selects displacive modes for first atom
        #data['includemagnetic002'] = 'true' #selects magnetic modes for second atom
        
        out = self.session.post(ISO_FORM_SITE, data=data)
        data = {}
        line_iter = out.iter_lines()

        data = data | self.grabData(line_iter,b'<br>')

        counter = 0  # keep track of which distortion we are on
        for line in line_iter:
            if b'RADIO' in line:
                counter += 1
                if counter == selection:  # grab data just for the one we want
                    items = line.decode('utf-8').split(' ', 3)
                    name = items[2].split('=')[1].strip('"')

                    val = items[3].split('=', 1)[1].strip('>"')
                    data[name] = val

            if b'</FORM>' in line:
                break
        
        return out, data

    def _set_data_m4(self, data, subcif, specify = False, basis = [], var_dict = {}): ### Maybe generator
        """
        Set All data using Method 4 in ISODISTORT
        """

        if self.verbose:
            print("Uploading Child Structure: ",subcif.split('/')[-1], " with basis ", basis)

        subfname = self._upload_cif(subcif, self.site_Dict['ISODISTORT'][0]) #Upload the child cif 
        data['input'] = 'uploadsubgroupcif'
        data['filename'] = subfname
        out = self.session.post(self.site_Dict['ISODISTORT'][-1], data=data) #submit the child for decomposition
        line_iter = out.iter_lines()


        #This iterates over each recommended basis
        data = data | self._grab_data(line_iter, b"ZZZ")
        data['input'] = 'distort'
        data['origintype'] = 'method4'

        if specify:
            basis_vars = ["basis11", "basis12", "basis13",
                          "basis21", "basis22", "basis23",
                          "basis31", "basis32", "basis33"]
            if not basis:
                raise ValueError("No basis specified. Exiting...\n"+\
                                 "Try specifying a basis or setting "+\
                                     "specify to False")


            if len(basis) != 9:
                print("Incorrect number of elements for basis, expected 9")
                raise ValueError("There are 9 elements in a basis")
            else:
                data['inputbasis'] = 'specify'
                data =  data | dict(zip(basis_vars,basis))

        ### Set defaults. Work in progress for future options
        data['chooseorigin'] = False
        data['trynearest'] = True
        data['dmax'] = 1.5
        data['zeromodes'] = False
        data = data | var_dict
        return out, data

#    def _set_data_m2(self, data, irrep_list, kvec_dict = {}, special_opd =
#                     False):
#        """
#        Set up Method 2
#        """
#        ir_num = len(irrep_list)
#        data['input'] = 'changesearch'
#        data['irrepcount'] = str(ir_num)
#        #add each kvec, +1 to account for python indexing
#        #[data["kvec"+str(i+1)] = kvec_dict[irrep_list[i]] for i in range(ir_num)]
#
#        #This takes us to the page where we select the irreps
#        out = self.session.post(self.site_Dict['ISODISTORT'][0], data = data)
#        line_iter = out.iter_lines()
#
#        data = data | self._grab_data(line_iter, b"ZZZ")
#        #Add each irrep from each kvec
#        [data["irrep"+str(i+1)] = irrep_list[i] for i in range(ir_num)]
#
#        #This takes us to the page where we select the order parameter
#        out = self.session.post(self.site_Dict['ISODISTORT'][0], data = data)
#
#        #If the user wants a special OPD, they will need to select that here.
#        opd_options = [i for i in out.text().decode('utf-8').split("\n") if
#                       "orderparam" in i]
#        opds = [i.split('"')[-2] for i in opd_options]
#
#        if special_opd:
#            for i in range(len(opds)):
#                print(f"Option {i+1}:\t{opds[i]}")
#            opd_idx = input(f"Please select from the options above[1-{ir_num}]: ")
#
#           while opd_idx-1 not in range(ir_num):
#               print("Invalid option")
#               opd_idx = input(f"Please enter a number between 1 and {ir_num}. ")
#
#            data["orderparam"] = opds[opd_idx-1]
#
#        else: #Default to the general OPD
#            #WIP
#            line_iter = out.iter_lines()
#            #data = data | self._grab_data(line_iter, b"ZZZ")
#            data['orderparam'] = opds[-1]
#
#        return data

    #This occurs after the basis is chosen
    def _post_distort(self, data, isoformat, output_dict = {},
                     generate_zipped_files=False):
        """Prepare the data for downloading.

        output_dict: options for the isodistort output, such as whether strain should be
                     included in the topas files, zipped files should be prepared, etc.
                     Non-exhaustive list of options to set to 'true' if desired:
                     'topasstrain' (include strain in topas file)
                     'treecif' (generate CIFs for all subgroups in tree)
                     'treetopas' (generate topas files for all subgroups in tree)

        """
        if not self.badFileQ:
            pass

        out = self.session.post(self.site_Dict['ISODISTORT'][-1], data=data)
        data = {}
        line_iter = out.iter_lines()

        data = data | self._grab_data(line_iter, b"ZZZ")

        data['origintype'] = isoformat
        data = data | output_dict

        # Potential error if there are more than 100? modes
        strings = list(filter(lambda n: b"mode0" in n, out.content.split(b'\n')))
        nums = [float((i.split(b"=")[3]).split(b'"')[1]) for i in strings]
        if len(nums) > 2:
            rss = np.sqrt(sum([i**2 for i in nums]))
        else:
            rss = 10

        return rss, data

    # I would like to be able to automatically find the transformation basis,
    # recommended by Gemini

    def _parse_cif_params(self, filepath: str) -> dict:
        """Robustly extracts unit cell parameters, ignoring standard uncertainties."""
        params = {'_cell_length_a': 1.0, '_cell_length_b': 1.0, '_cell_length_c': 1.0,
              '_cell_angle_alpha': 90.0, '_cell_angle_beta': 90.0, '_cell_angle_gamma': 90.0}

        with open(filepath, 'r') as f:
            for line in f:
                for key in params:
                    if line.startswith(key):
                        # Extract the float, stripping out uncertainties like '5.43(1)'
                        val_str = line.split()[1].split('(')[0]
                        params[key] = float(val_str)
        return params

    def _get_metric_tensor(self, params: dict) -> np.ndarray:
        """Constructs the metric tensor from lattice parameters."""
        a = params['_cell_length_a']
        b = params['_cell_length_b']
        c = params['_cell_length_c']
        al = np.radians(params['_cell_angle_alpha'])
        be = np.radians(params['_cell_angle_beta'])
        ga = np.radians(params['_cell_angle_gamma'])

        return np.array([
            [a**2, a*b*np.cos(ga), a*c*np.cos(be)],
            [a*b*np.cos(ga), b**2, b*c*np.cos(al)],
            [a*c*np.cos(be), b*c*np.cos(al), c**2]
            ])

    def _findBasis(self, child_file: str, parent_file: str) -> list:
        """
        Determines the transformation basis matrix M that maps the parent unit cell
        to the child unit cell using metric tensor analysis.
        """
        p_params = self._parse_cif_params(parent_file)
        c_params = self._parse_cif_params(child_file)
    
        G_p = self._get_metric_tensor(p_params)
        G_c = self._get_metric_tensor(c_params)
    
        # The ideal volume expansion ratio is the determinant of the basis matrix
        vol_p = np.sqrt(np.linalg.det(G_p))
        vol_c = np.sqrt(np.linalg.det(G_c))
        target_det = round(vol_c / vol_p)
    
        # Generate candidate basis vectors (domain covers standard phase transitions)
        domain = [-2, -1, 0, 1, 2]
        candidate_vectors = [np.array(v) for v in itertools.product(domain, repeat=3)]
    
        # Filter candidate vectors by length matching the child's a, b, c axes
        # A 15% tolerance on the squared length accounts for lattice strain 
        tol = 0.15 
        c_diag = np.diag(G_c)
    
        valid_a = [v for v in candidate_vectors if abs((v @ G_p @ v) - c_diag[0]) < c_diag[0] * tol]
        valid_b = [v for v in candidate_vectors if abs((v @ G_p @ v) - c_diag[1]) < c_diag[1] * tol]
        valid_c = [v for v in candidate_vectors if abs((v @ G_p @ v) - c_diag[2]) < c_diag[2] * tol]
    
        best_basis = None
        best_error = float('inf')
    
        # Construct candidate matrices and test them
        for va in valid_a:
            for vb in valid_b:
                for vc in valid_c:
                    M = np.array([va, vb, vc])
                    
                    # Determinant must match the expected volume ratio to preserve handedness
                    if round(np.linalg.det(M)) == target_det:
                        
                        # Calculate resulting metric tensor and find the Frobenius norm difference
                        G_calc = M @ G_p @ M.T
                        error = np.linalg.norm(G_calc - G_c)
    
                        if error < best_error:
                            best_error = error
                            best_basis = M.flatten().tolist()
    
        if best_basis is None:
            if self.verbose:
                print("Could not find a valid integer transformation matrix within the domain.")
            return [1, 0, 0, 0, 1, 0, 0, 0, 1] # Fallback to identity
    
        if self.verbose:
            print(f"Basis found!\n{best_basis}")
    
        return [int(x) for x in best_basis]

    """
    def _find_basis(self, child_file, parent_file):
        fc = open(child_file,'r').readlines()
        fp = open(parent_file,'r').readlines()
        
        #I am given only the parent/child cell parameters
        #Assuming that the out of plane axis is the same... (c axis?)
        p_params = [float(i.split()[-1]) for i in fp if 'cell_length' in i]
        c_params = [float(i.split()[-1]) for i in fc if 'cell_length' in i]
        
        #From this, I need to determine how the unit cell params are related
        nums = [round(i / j, 1) for i, j in zip(p_params, c_params)]
        
        #Determine how to build the matrix
        rt2_indices = [i for i, x in enumerate(nums) if abs(x - 0.7) <= 0.11]
        
        
        mat = np.zeros((3,3))
        
        #Build the matrix (1st working prototype)
        for i in range(3):
            for j in range(3):
                
                if len(rt2_indices) > 1:
                    mat[i,j] = 1
                
                    if i == rt2_indices[1]:
                        if j == rt2_indices[0]:
                            mat[i,j] = 1
                        
                        if j == rt2_indices[1]:                    
                            mat[i,j] = -1
                        
                if abs(nums[i] - 0.7) >= 0.11 and abs(nums[j] - 0.7) >= 0.11:
                    mat[i,j] = int(1/nums[i])
        
        #check the matrix, swapping rows if needed
        if np.linalg.det(mat) <= 0:
            if len(rt2_indices) > 1:
                temp1 = np.copy(mat[rt2_indices[0],:])
                temp2 = np.copy(mat[rt2_indices[1],:])
            
                mat[rt2_indices[0],:] = temp2
                mat[rt2_indices[1],:] = temp1

            else:
                temp1 = np.copy(mat[0,:])
                temp2 = np.copy(mat[1,:])
                
                mat[0,:] = temp2
                mat[1,:] = temp1
                
        basis = [int(i) for i in list(mat.flatten())] 
        
        if self.verbose:
            print(f"Basis found! \n{basis}")
        
        return basis
    """
    #this is what I invoke to do a distortion in ISODISTORT 
    def isodistort(self, cifname, outfname, method=0, var_dict={}, 
                        isoformat=['distortionfile'],selection=1, subcif = "", 
                        specify = True, basis = [1,-1,0,1,1,0,0,0,1], 
                        generate_tree_zip = False, output_dict={},
                        verbose = False):
        
        """Interacts with the ISODISTORT website to get distortion modes.

        Args:
            cifname (str): The name of the local cif file you want to use.
            outfname (str): The name of the file where you want the ISODISTORT
                output saved.
            method (int): Method number to be used by the ISODISTORT server. The
                currently available method numbers are 3 and 4.
            var_dict (dict): Variables to pass to ISODISTORT to set up the
                subgroup symmetry, lattice, and basis. The required dictionary
                keys depend on the method number chosen, as described below.

                Method 3: Keys and default values are given below. It defaults to
                P1 symmetry and an identity matrix for the supercell basis.\n
                    'subgroupsym' = '1 P1 C1-1'\n
                    'pointgroupsym' = '0'\n
                    'latticetype' = 'direct'\n
                    'centering' = 'd' (for default)\n
                    'basis11' = '1'\n
                    'basis12' = '0'\n
                    'basis13' = '0'\n
                    'basis21' = '0'\n
                    'basis22' = '1'\n
                    'basis23' = '0'\n
                    'basis31' = '0'\n
                    'basis32' = '0'\n
                    'basis33' = '1'\n
                Note that the 'subgroupsym' value can simply be the space group
                number (as a string) for the desired subgroup. It is not
                recommended to use the space group symbol alone, since this is
                not always read correctly.
            isoformat (str): format of the output file requested from the
                ISODISTORT server. Allowed values are:\n
                    'isovizdistortion'\n
                    'isovizdiffraction'\n
                    'structurefile'\n
                    'distortionfile'\n
                    'domains'\n
                    'primary'\n
                    'modesdetails'\n
                    'completemodesdetails'\n
                    'topas'\n
                    'fullprof'\n
                    'irreps'\n
                    'tree'\n
                See https://stokes.byu.edu/iso/isodistorthelp.php#savedist for
                information about each format.
            selection (int): The number of the desired distortion from the list
                of possible distortions provided by ISODISTORT, starting from 1
                at the top and increasing as you move downward through the list.
                Default value is 1.
            generate_tree_zip (boolean): True if zipped directories containing CIFs
                and topas files for the full subgroup tree are desired. Only
                applicable if 'tree' is chosen as the isoformat for Method 3.
                Output will include the tree file and the zipped directories.
            output_dict (dictionary): Various other options for the isodistort
                output. Currently, the only supported option is:\n
                    'topasstrain' : 'true'\n
                which includes strain parameters in the topas files.
        """

        self.error_tracker = cifname
        methodlist = [2,3,4]

        ### inform the user if there is a problem before running the code below
        if not set(isoformat).issubset(self.distort_opts):
            raise Exception(f'{isoformat} is not a valid format. Acceptable options are:\n'
                  +'isovizdistortion\n'+'isovizdiffraction\n'+
                  'structurefile (which generates a cif)\n'+'distortionfile\n'+
                  'domains\n'+'primary\n'+'modesdetails\n'+'completemodesdetails\n'
                  + 'topas\n'+'fullprof\n'+'irreps\n'+'tree\n'+
                  'Please try again with one or more of these formats.')

        if method not in methodlist:
            raise Exception(f'"{method}" is not a valid method number. '+
                           f'Acceptable options are:\n{methodlist}\n'+
                            'Please try again with one of these methods.\n'+
                            'Additional methods may become available in the future.')


        # if everything is good, move on to the interaction with ISODISTORT
        if self.verbose:
            print("Uploading Parent Structure:\t",cifname.split('/')[-1])

        parentcif = self._upload_cif(cifname, self.site_Dict['ISODISTORT'][0])
        out1, data1 = self._parent_cif(parentcif, self.site_Dict["ISODISTORT"][-1])


        # From here we can include magnetism. Other distortions are possible in the future
        # Detect if child is magnetic automatically
        with open(subcif,'r') as cfile:
            childstr = cfile.read()

        if 'magn' in childstr: # or magQ
            if self.verbose:
                print('Adding in magnetic distortions...')
            #Not sure if 001 is always correct...
            data1 = data1 | {"includemagnetic001":"true"}


        ########## METHOD 2 ##########################################
        #if method == 2:


        ########## METHOD 3 ##########################################
        if method == 3: ### Not updated to handle a isoformat as a list!
            print('WARNING!!! The isoformat variable format has changed from a'+
                  " string to a list, and this function has not been updated!")
            raise Exception("NOT UPDATED! Will crash!")
            out2, data2 = self._set_data_m3(out1, data1, var_dict = var_dict, selection = selection)
            if not generate_tree_zip:
                out3, data3 = self._post_distort(data2, isoformat, output_dict)
                out4 = self._postDisplayDistort(data3, outfname)
            if generate_tree_zip:
                if isoformat == 'tree':
                    output_dict['treecif'] = 'true'
                    output_dict['treetopas'] = 'true'
                    out3, data3 = self._post_distort(data2, isoformat, output_dict)
                    out4 = self._postDisplayDistort(data3, outfname) # generate tree file
                    # now generate zipped directories
                    # first, find the file names of the zipped directories
                    filedict = self._find_zip_file_name(out4)
                    # download the zipped topas directory
                    data3['origintype'] = 'topaszip'
                    data3['input'] = 'download'
                    data3['zipfilename'] = filedict['topaszipname']
                    self._postDisplayDistort(data3, outfname+'_topas.zip', zipped=True)
                    # download the zipped cif directory
                    data3['origintype'] = 'topaszip'
                    data3['zipfilename'] = filedict['cifzipname']
                    self._postDisplayDistort(data3, outfname+'_cif.zip', zipped=True)
                else:
                    print('To generate zipped directories of topas and cif files from a subgroup tree,')
                    print("you must set isoformat to 'tree'.")
                    out3 = []
                    data3 = []
                    out4 = []

        ########## METHOD 4 ########################################
        if method == 4:
            if self.verbose:
                print("Selecting Method 4 in ISODISTORT")


            out2, data2 = self._set_data_m4(data1, subcif, specify = specify, 
                                     basis = basis, var_dict = var_dict)

            if not self.basis_rec:
                if self.verbose:
                    print("No recommended basis from ISODISTORT"+
                          "\nFinding a potential basis...")
                basis = self._find_basis(subcif, cifname)
                specify = True

                out2, data2 = self._set_data_m4(data1, subcif, specify = specify, 
                                         basis = basis, var_dict = var_dict)

            else: #Hasn't been updated since Gemini's edits
                if self.verbose:
                    print("There are multiple bases.\nFinding optimal basis...")

                best_basis = 100
                for basis in self.basis_rec:
                    items = basis[0].split(" ")
                    int_basis = [int(i) for i in items if i]
                    basis = [str(i)+"/"+str(int_basis[-1]) for i in int_basis[:-1]]
                    specify = True
                    out2, d2temp = self._set_data_m4(data1, subcif, specify = specify, 
                                         basis = basis, var_dict = var_dict)
                    rss, data3 = self._post_distort(data2, 'modedetails')
                    if rss < best_basis:
                        best_basis = rss
                        data2 = d2temp

                if self.verbose and best_basis < 10:
                    print(f"The most optimal basis is {basis} with an As value of {best_basis}")
                elif best_basis >= 10:
                    print("There were no successful distortions")
                    self.badFileQ = True
                    return

            #These lines force all calculations to be done via nearest site matching
            #Setting this to false and commenting out data2.pop uses the more robust method
            data2['trynearest'] = "true"
            data2.pop('dmax')

            for i in range(len(isoformat)):
                if self.verbose:
                    print(f"Selecting data for extraction: {isoformat[i]}")

                ### This is where we pass in what output we want from ISODISTORT
                out3, data3 = self._post_distort(data2, isoformat[i])
                if self.verbose:
                    print(f"Ready for Data Extraction: {isoformat[i]}\n")

                ### AD HOC cleanup step ---  needs to be fixed!!! Won't work if there is a nan, or if there are additional numbers in the code beyond mode amplitudes
                data3 = {key: value.split('"')[-2] if is_number(value) and '"' in value else value for key,value in data3.items()}
                data3 = {key: " ".join(value.split('"')[1:]) if 'size' in value else value for key,value in data3.items()} 

                res_list = outfname.split(".")
                res_list.insert(1,"".join(["-", isoformat[i], "."]))
                res_name = "".join(res_list)

                #I should make this its own function
                if len(isoformat) > 1: #If there are multiple outputs, autmatically create the appropriate subdirectories
                    pathlist = outfname.split("/")
                    pathlist.insert(-1,isoformat[i])

                    if not os.path.exists("/".join(pathlist[:-1])):
                        os.makedirs("/".join(pathlist[:-1]))
                    res_name = "/".join(pathlist)

                self._post_process(data3,self.site_Dict["ISODISTORT"][-1],
                                  res_name)
            return

    ### BATCH functions
    def run_batch(self, importDir, exportDir, ISOoption, 
                 options=[b"savecif"], method = 0, childFiles = ""):
        """
        

        Parameters
        ----------
        importDir : str
            Directory of input files (folder path)
        exportDir : str
            Directory of output files (folder path)
        ISOoption : str
            ISOTROPY tool you want to use
        options : str, optional
            The associated options for the ISOTROPY tool in use. 
            The default is [b"savecif"].
        childFiles : str, optional
            Option to upload an additional file. Needed in ISODISTORT method 4
            The default is "".
        verbose : TYPE, optional
            DESCRIPTION. The default is False.

        Raises
        ------
        Exception
            DESCRIPTION.

        Returns
        -------
        list of dict
            Per-file ISOCIF results; a CSV screening report is also written.

        """
        import_dir = Path(importDir)
        export_dir = Path(exportDir)

        if ISOoption == "ISOCIF":
            export_dir.mkdir(parents=True, exist_ok=True)
            ordered_options = list(options)
            ordered_options.sort(key=lambda option: option == b"savecif")
            results = []
            for file_path in sorted(import_dir.iterdir()):
                if not file_path.is_file() or file_path.suffix.lower() != ".cif":
                    continue
                result = self.ISOCIF(
                    str(file_path), str(export_dir / file_path.name),
                    options=ordered_options)
                result = result or {"status": "error", "input": str(file_path),
                                    "output": None, "warnings": (),
                                    "error": "ISOCIF did not return a result."}
                if result.get("status") == "cleaned":
                    report_status = "accepted"
                elif result.get("status") == "discarded":
                    report_status = "rejected_disorder"
                else:
                    report_status = "error"
                export_file = export_dir / file_path.name
                if (report_status != "accepted" and export_file.exists()
                        and export_file.resolve() != file_path.resolve()):
                    # A failed re-run must not leave an older CIF looking like
                    # the current run accepted it.
                    export_file.unlink()
                results.append({
                    "source_cif": file_path.name,
                    "status": report_status,
                    "encoded_issues": " | ".join(result.get("encoded_issues", ())),
                    "isocif_warnings": " | ".join(result.get("warnings", ())),
                    "error": result.get("error", "")
                })

            report_path = export_dir / "isocif_screening_report.csv"
            with report_path.open("w", newline="", encoding="utf-8") as report_file:
                writer = csv.DictWriter(
                    report_file,
                    fieldnames=["source_cif", "status", "encoded_issues",
                                "isocif_warnings", "error"])
                writer.writeheader()
                writer.writerows(results)
            return results

        ###Count the files to be collected
        num_files = [f for f in os.listdir(importDir) if os.path.isfile(os.path.join(importDir,f))] #os.listdir(importDir)
        if bool(childFiles):
            parents = [k for i,j,k in os.walk(importDir)][0]
            children = [k for i,j,k in os.walk(childFiles)][0]
            temp = [[p,[c for c in children if c[:-4] == p[:-7]]] 
                    for p in parents]
            #Put the result into an organized dictionary. This way we can get all the parents with all the children
            childDict = {}
            for i in range(len(parents)):
                childDict[temp[i][0]] = temp[i][-1]

        begin_time = time.time()
        time_elapsed = []
        for i in num_files:
            self.badFileQ = False # Reset the default
            #If we have sent more than 10 requests to the server in less than 30s
            #we risk running into server protection issues. This block of code should
            #help us prevent that
            time_elapsed.append(time.time() - begin_time)
            if len(time_elapsed) >= 10:

                if time_elapsed[-1] < 30:
                    if self.verbose:
                        print("Bypassing the server defense systems")
                    time.sleep(30-time_elapsed[-1])
                    time_elapsed = []

            if self.verbose:
                print(f"Processing {i} in {ISOoption}.")
                print(f"\rFile {num_files.index(i)+1}/{len(num_files)}...")

            ### If we want to use the ISOCIF option
            if ISOoption == "ISOCIF":
                self.ISOCIF(importDir+i,exportDir+i,
                            options = options)

            ### If we want to use ISODISTORT
            elif ISOoption == "ISODISTORT":
                if method == 3:
                    self.isodistort(importDir+i,exportDir+i, method = 3)

                if method == 4:
                    for k in childDict[i]: #This should loop over each child structure. We are already looping over each parent structure (i)
                        outfname = k[:-4] + i[-7:-4] + k[-4:]
                        self.isodistort(importDir + i, exportDir+outfname,
                                                 subcif = childFiles + k,
                                                 method = 4, isoformat = options)

            if self.badFileQ:
                if i not in self.badFileList:
                    self.badFileList.append(i)


        if self.verbose:
            print("\nAll files processed!")

        if not self.raise_errors:
            f = open(exportDir+"summary.txt", 'w')
            nicelist = ["\n" + i for i in self.badFileList if i]
            f.write("List of bad files:\n\n" + "".join(nicelist)[1:-1])
            f.close()
            if self.verbose:
                print("Report file generated")
            

        
        return

    ### ISOSUBGROUP capabilities (New in version 3)
    def _resolve_spacegroup(self, spacegroup):
        """Resolves space group name or number to a valid option value from the server."""
        try:
            val = int(spacegroup)
            return "no selection", str(val)
        except ValueError:
            pass

        spacegroup_str = str(spacegroup).strip()
        url = self.site_Dict['ISOSUBGROUP'][0]
        r = self.session.get(url)
        if r.status_code != 200:
            raise ConnectionError(f"Failed to fetch ISOSUBGROUP main page: {r.status_code}")
        
        select_match = re.search(r'<select\s+[^>]*name="spacegroup"[^>]*>(.*?)</select>', r.text, re.DOTALL | re.IGNORECASE)
        options = []
        if select_match:
            select_content = select_match.group(1)
            options_matches = re.findall(r'<option([^>]*)>(.*?)(?=<option|</select>|$)', select_content, re.IGNORECASE | re.DOTALL)
            for attrs, text in options_matches:
                text_clean = re.split(r'</option>', text, flags=re.IGNORECASE)[0].strip()
                options.append(text_clean)
        
        for opt in options:
            if spacegroup_str.lower() in opt.lower():
                return opt, ""
        
        raise IsoOptionError(f"Space group '{spacegroup}' not found in the ISOSUBGROUP list.")

    def _resolve_kvector(self, html_content, kvec_name, user_kvec):
        """Parses the k-vector selection options and returns the matching value."""
        select_match = re.search(rf'<select\s+[^>]*name="{kvec_name}"[^>]*>(.*?)</select>', html_content, re.DOTALL | re.IGNORECASE)
        if not select_match:
            raise IsoOptionError(f"Could not find select field '{kvec_name}' in the response.")
        
        select_content = select_match.group(1)
        options_matches = re.findall(r'<option([^>]*)>(.*?)(?=<option|</select>|$)', select_content, re.IGNORECASE | re.DOTALL)
        options = []
        for attrs, text in options_matches:
            text_clean = re.split(r'</option>', text, flags=re.IGNORECASE)[0].strip()
            val_match = re.search(r'value\s*=\s*"([^"]*)"', attrs, re.IGNORECASE)
            val = val_match.group(1) if val_match else text_clean
            options.append((val.strip(), text_clean))
            
        user_kvec_str = str(user_kvec).strip().lower()
        for val, text in options:
            if user_kvec_str in val.lower() or user_kvec_str in text.lower():
                return val
                
        raise IsoOptionError(f"K-vector '{user_kvec}' not found in the options for '{kvec_name}'. Available: {[t for v, t in options]}")

    def _resolve_irrep(self, html_content, irrep_name, user_irrep):
        """Parses the IR selection options and returns the matching value."""
        select_match = re.search(rf'<select\s+[^>]*name="{irrep_name}"[^>]*>(.*?)</select>', html_content, re.DOTALL | re.IGNORECASE)
        if not select_match:
            raise IsoOptionError(f"Could not find select field '{irrep_name}' in the response.")
        
        select_content = select_match.group(1)
        options_matches = re.findall(r'<option([^>]*)>(.*?)(?=<option|</select>|$)', select_content, re.IGNORECASE | re.DOTALL)
        options = []
        for attrs, text in options_matches:
            text_clean = re.split(r'</option>', text, flags=re.IGNORECASE)[0].strip()
            val_match = re.search(r'value\s*=\s*"([^"]*)"', attrs, re.IGNORECASE)
            val = val_match.group(1) if val_match else text_clean
            options.append((val.strip(), text_clean))
            
        user_irrep_str = str(user_irrep).strip().lower()
        if user_irrep_str == "all":
            for val, text in options:
                if "*all" in val.lower() or "all" in text.lower():
                    return val
                    
        for val, text in options:
            if user_irrep_str in val.lower() or user_irrep_str in text.lower():
                return val
                
        raise IsoOptionError(f"Irreducible representation '{user_irrep}' not found in the options for '{irrep_name}'. Available: {[t for v, t in options]}")

    def _extract_hidden_fields(self, html_content):
        """Extracts all hidden form inputs from the HTML content."""
        data = {}
        pattern = r'<input[^>]*type="hidden"[^>]*>'
        inputs = re.findall(pattern, html_content, re.IGNORECASE)
        for inp in inputs:
            name_match = re.search(r'name="([^"]*)"', inp, re.IGNORECASE)
            val_match = re.search(r'value="([^"]*)"', inp, re.IGNORECASE)
            if name_match and val_match:
                data[name_match.group(1)] = val_match.group(1)
        return data

    def _parse_table(self, html_content):
        """Parses the resulting HTML table into a list of dictionaries."""
        table_match = re.search(r'<table.*?>(.*?)</table>', html_content, re.DOTALL | re.IGNORECASE)
        if not table_match:
            return []
        table_body = table_match.group(1)
        
        headers = re.findall(r'<th\b[^>]*>(.*?)</th>', table_body, re.DOTALL | re.IGNORECASE)
        headers = [h.strip() for h in headers]
        
        rows = []
        row_segments = table_body.split('</tr>')
        for segment in row_segments:
            cells = re.findall(r'<td\b[^>]*>(.*?)</td>', segment, re.DOTALL | re.IGNORECASE)
            if cells:
                cells = [c.strip() for c in cells]
                row_dict = {}
                for idx, val in enumerate(cells):
                    header = headers[idx] if idx < len(headers) else f"Col{idx}"
                    row_dict[header] = val
                rows.append(row_dict)
        return rows

    def isosubgroup(self, spacegroup, kvecs, irreps=None,
                    settingaxesm="a(b)c", settingcell="1", settingaxeso="abc",
                    settingaxesh="h", settingorigin="2", settingssg="standard",
                    irrepcount=1, kparams=None, nmodstars=None, magnetics=None,
                    irrepopds=None, display_options=None):
        """
        Interacts with the ISOSUBGROUP package of the ISOTROPY suite to list isotropy subgroups.

        Parameters
        ----------
        spacegroup : int or str
            Parent space group number (e.g. 123) or name (e.g. "P4/mmm").
        kvecs : str or list of str
            k-vector(s) (e.g. "M", or ["M"] * irrepcount).
        irreps : str or list of str, optional
            Irreducible representation(s) (e.g. "M2-", or ["M2-"] * irrepcount).
            Use "all" to get all subgroups for all IRs. Defaults to "all".
        settingaxesm : str, optional
            Monoclinic axes orientation choice. Default is "a(b)c".
        settingcell : str, optional
            Monoclinic cell choice (1, 2, 3). Default is "1".
        settingaxeso : str, optional
            Orthorhombic axes orientation choice. Default is "abc".
        settingaxesh : str, optional
            Trigonal axes choice (h, r). Default is "h" (hexagonal).
        settingorigin : str, optional
            Origin choice (1, 2). Default is "2".
        settingssg : str, optional
            Superspace group setting (standard, basic). Default is "standard".
        irrepcount : int, optional
            Number of superposed irreducible representations. Default is 1.
        kparams : dict, optional
            Custom k-vector parameters (e.g. {"kparam11": "0.25"}).
        nmodstars : int, str or list, optional
            Number of independent incommensurate modulations for each IR. Default is 0.
        magnetics : bool or list of bool, optional
            Whether each IR is magnetic. Default is False.
        irrepopds : str or list of str, optional
            Order parameter direction (OPD) for each IR. Default is "".
        display_options : dict, optional
            Booleans indicating which columns to display. Supported keys:
                - 'set_opd' (default True)
                - 'set_opd_vector' (default True)
                - 'set_subgroup' (default True)
                - 'set_basis' (default True)
                - 'set_origin' (default True)
                - 'set_size' (default True)
                - 'set_index' (default True)
                - 'set_cont' (default False)
                - 'set_spec' (default False)
                - 'domains' (default False)
                - 'secondary' (default False)
                - 'kactive' (default False)

        Returns
        -------
        list of dict
            A list of dictionaries, where each dictionary represents a row in the resulting table.
        """
        # Ensure inputs are lists
        if isinstance(kvecs, (str, bytes)):
            kvecs = [kvecs] * irrepcount
        elif not isinstance(kvecs, (list, tuple)):
            kvecs = [kvecs] * irrepcount
            
        if irreps is None:
            irreps = ["all"] * irrepcount
        elif isinstance(irreps, (str, bytes)):
            irreps = [irreps] * irrepcount
        elif not isinstance(irreps, (list, tuple)):
            irreps = [irreps] * irrepcount
            
        if nmodstars is None:
            nmodstars = ["0"] * irrepcount
        elif isinstance(nmodstars, (int, str)):
            nmodstars = [str(nmodstars)] * irrepcount
        else:
            nmodstars = [str(n) for n in nmodstars]
            
        if magnetics is None:
            magnetics = [False] * irrepcount
        elif isinstance(magnetics, bool):
            magnetics = [magnetics] * irrepcount
            
        if irrepopds is None:
            irrepopds = [""] * irrepcount
        elif isinstance(irrepopds, (str, bytes)):
            irrepopds = [irrepopds] * irrepcount

        # Setup default display options
        default_display = {
            "set_opd": True,
            "set_opd_vector": True,
            "set_subgroup": True,
            "set_basis": True,
            "set_origin": True,
            "set_size": True,
            "set_index": True,
            "set_cont": False,
            "set_spec": False,
            "domains": False,
            "secondary": False,
            "kactive": False
        }
        if display_options:
            default_display.update(display_options)

        # Step 1: Submit space group
        sg_option, sg_num = self._resolve_spacegroup(spacegroup)
        payload1 = {
            "input": "spacegroup",
            "spacegroup": sg_option,
            "spacegroup2": sg_num,
            "irrepcount": str(irrepcount),
            "settingaxesm": settingaxesm,
            "settingcell": settingcell,
            "settingaxeso": settingaxeso,
            "settingaxesh": settingaxesh,
            "settingorigin": settingorigin,
            "settingssg": settingssg
        }
        
        url = self.site_Dict['ISOSUBGROUP'][1]
        if self.verbose:
            print(f"Submitting Step 1: spacegroup={spacegroup}")
        r1 = self.session.post(url, data=payload1)
        if r1.status_code != 200:
            raise ConnectionError(f"Step 1 failed with status code {r1.status_code}")
        
        # Step 2: Submit k-vector
        html2 = r1.text
        payload2 = self._extract_hidden_fields(html2)
        payload2["input"] = "kvector"
        
        for i in range(1, irrepcount + 1):
            kvec_val = self._resolve_kvector(html2, f"kvec{i}", kvecs[i-1])
            payload2[f"kvec{i}"] = kvec_val
            payload2[f"nmodstar{i}"] = nmodstars[i-1]
            if magnetics[i-1]:
                payload2[f"magnetic{i}"] = "true"
                
            # Add custom k-parameters if provided
            if kparams:
                for kp_key, kp_val in kparams.items():
                    if kp_key.startswith(f"kparam") and kp_key.endswith(str(i)):
                        payload2[kp_key] = kp_val

        if self.verbose:
            print(f"Submitting Step 2: kvecs={kvecs}")
        r2 = self.session.post(url, data=payload2)
        if r2.status_code != 200:
            raise ConnectionError(f"Step 2 failed with status code {r2.status_code}")

        # Step 3: Submit IR selection and options
        html3 = r2.text
        payload3 = self._extract_hidden_fields(html3)
        payload3["input"] = "irrep"
        
        for i in range(1, irrepcount + 1):
            irrep_val = self._resolve_irrep(html3, f"irrep{i}", irreps[i-1])
            payload3[f"irrep{i}"] = irrep_val
            payload3[f"irrepopd{i}"] = irrepopds[i-1]
            
        for key, val in default_display.items():
            if val:
                payload3[key] = "true"

        if self.verbose:
            print(f"Submitting Step 3: irreps={irreps}")
        r3 = self.session.post(url, data=payload3)
        if r3.status_code != 200:
            raise ConnectionError(f"Step 3 failed with status code {r3.status_code}")

        # Step 4: Parse resulting table
        html4 = r3.text
        return self._parse_table(html4)


def is_number(string):
    pattern = r'^\s*"?\s*-?\d+(\.\d+)\s*"?\s*$'
    pattern = r'\d+'
    return bool(re.search(pattern, string))


#%% CSD Data Harvesting
base = "/home/isaac/Dropbox/Campbell-Burkholder/chiral-HOIP/Concrete-Examples/"

### Where to collect the files for processing
#stage1 = "RawCIFs/" #Where the raw CIFs are
#stage2 = "clean-frameworks/" #Where the clean CIFs are
#stage3 = "/Stage3-P1symmetry/" #Where p1 symmetry files are
#stage4 = "parent-structures/"
#stage5 = "ISODISTORT-results/"

if __name__ == "__main__":
    iso = Isopy(verbose = True, errorsQ = False)
    
    # Demonstration of the new ISOSUBGROUP capability:
    print("Running ISOSUBGROUP demonstration...")
    try:
        rows = iso.isosubgroup(123, "M", "M2-", display_options={"secondary": True})
        print("\n--- PARSED ISOSUBGROUP TABLE ---")
        for r in rows:
            print(r)
    except Exception as e:
        print(f"ISOSUBGROUP error: {e}")
        
# Keep examples opt-in: importing this module must not contact ISOTROPY or
# access user-specific files. Call isodistort explicitly from a driver.
# iso.isodistort(...)
#iso.run_batch(base+stage1, base+stage2, ISOoption="ISOCIF")
# iso.run_batch(base+stage2,base+stage3, ISOoption="ISOCIF", options = [b"p1reduction", b"savecif"], verbose = True)
#iso.run_batch(base+stage4, base+stage5, method  = 4, childFiles = base+stage2, 
#             ISOoption = "ISODISTORT", 
#             options = ['completemodesdetails','distortionfile','primary'])

#%% Debugging
